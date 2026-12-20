//! Experimental direct triangle surface extraction on a Freudenthal sampling grid.
//! Only crossing edges and boundary polygons are retained. No volume mesh is built.
use crate::{MeshingError, Point, cross, dot, implicit::ScalarField, quads::Band, sub};
use serde::{Deserialize, Serialize};

#[derive(Serialize, Deserialize)]
pub struct TriangleMesh {
    pub points: Vec<Point>,
    pub faces: Vec<[usize; 3]>,
    pub labels: Vec<u8>,
}

impl TriangleMesh {
    /// Align unambiguous translated images before validating the final mesh.
    pub fn align_caps(&mut self, bounds: [Point; 2], axes: [bool; 3]) {
        crate::implicit::weld_periodic_images(&mut self.points, bounds, axes);
    }

    /// Require identical translated cap triangles on selected axes.
    pub fn pairs(&self, bounds: [Point; 2], axes: [bool; 3]) -> Result<[Vec<[usize; 2]>; 3]> {
        crate::implicit::periodic_pairs(&self.points, &self.faces, bounds, axes)
            .map_err(MeshingError::GenerationFailed)
    }

    /// Maximum distance from supplied wall samples to the extracted wall.
    /// Exclude box caps so they cannot conceal missing features on seams.
    pub fn wall_distance(&self, samples: &[Point]) -> Result<f64> {
        use crate::bvh::{Tree, bounding_box, closest_on_triangle};
        if samples.is_empty() || samples.iter().flatten().any(|x| !x.is_finite()) {
            return Err(MeshingError::InvalidOptions(
                "expected nonempty finite wall samples".into(),
            ));
        }
        let walls: Vec<_> = self
            .faces
            .iter()
            .zip(&self.labels)
            .filter(|&(_, label)| *label < 2)
            .map(|(f, _)| f.map(|i| self.points[i]))
            .collect();
        let tree = Tree::new(&walls.iter().copied().map(bounding_box).collect::<Vec<_>>());
        let mut worst = 0_f64;
        for &p in samples {
            let (_, d2, ()) = tree
                .closest(p, |i| {
                    let v = sub(p, closest_on_triangle(p, walls[i]).0);
                    (dot(v, v), ())
                })
                .ok_or_else(|| fail("No wall triangle for reference sample"))?;
            worst = worst.max(d2);
        }
        Ok(worst.sqrt())
    }
}

/// Check oriented manifold topology and triangle quality. Intersections are not certified.
pub fn validate(mesh: &TriangleMesh) -> Result<(f64, f64)> {
    if mesh.faces.len() != mesh.labels.len() || mesh.points.iter().flatten().any(|v| !v.is_finite())
    {
        return Err(fail("Invalid surface arrays"));
    }
    if mesh.faces.is_empty() {
        return Ok((0., 0.));
    }
    let mut minimum = 1f64;
    let mut volume = 0.;
    let origin = mesh.points[0];
    let n = mesh.points.len();
    let mut directed = Vec::with_capacity(3 * mesh.faces.len());
    for face in &mesh.faces {
        if face.iter().any(|&i| i >= n) {
            return Err(fail("Invalid triangle index"));
        }
        let [a, b, c] = face.map(|i| sub(mesh.points[i], origin));
        let normal = cross(sub(b, a), sub(c, a));
        let sum = dot(sub(b, a), sub(b, a)) + dot(sub(c, b), sub(c, b)) + dot(sub(a, c), sub(a, c));
        let q = 2. * 3f64.sqrt() * dot(normal, normal).sqrt() / sum;
        if !q.is_finite() || q <= 0. {
            return Err(fail("Degenerate surface triangle"));
        }
        minimum = minimum.min(q);
        volume += dot(a, cross(b, c)) / 6.;
        for i in 0..3 {
            directed.push([face[i], face[(i + 1) % 3]]);
        }
    }
    if !closed_oriented_manifold(&mesh.faces, directed, n) {
        return Err(fail("Surface is not a closed oriented two-manifold"));
    }
    if !volume.is_finite() || volume <= 0. {
        return Err(fail("Nonpositive surface volume"));
    }
    Ok((minimum, volume))
}
/// Every directed edge appears once and its reverse once, and the faces around each
/// vertex form one cycle. Sorting replaces hashing: this runs on every result.
fn closed_oriented_manifold(faces: &[[usize; 3]], mut directed: Vec<[usize; 2]>, n: usize) -> bool {
    directed.sort_unstable();
    if directed.windows(2).any(|w| w[0] == w[1])
        || directed
            .iter()
            .any(|&[a, b]| directed.binary_search(&[b, a]).is_err())
    {
        return false;
    }
    // Link of each vertex as directed edges (next, previous corner), grouped by vertex.
    let mut start = vec![0usize; n + 1];
    for face in faces {
        for &v in face {
            start[v + 1] += 1;
        }
    }
    for v in 0..n {
        start[v + 1] += start[v];
    }
    let mut fill = start.clone();
    let mut link = vec![[0usize; 2]; start[n]];
    for &[a, b, c] in faces {
        for (v, edge) in [(a, [b, c]), (b, [c, a]), (c, [a, b])] {
            link[fill[v]] = edge;
            fill[v] += 1;
        }
    }
    (0..n).all(|v| {
        let ring = &link[start[v]..start[v + 1]];
        if ring.is_empty() {
            return true;
        }
        // Walk the cycle from the first link edge; it must visit every edge.
        let mut current = ring[0][1];
        for steps in 1..=ring.len() {
            match ring.iter().find(|e| e[0] == current) {
                Some(e) if e == &ring[0] => return steps == ring.len(),
                Some(e) => current = e[1],
                None => return false,
            }
        }
        false
    })
}

type Result<T> = std::result::Result<T, MeshingError>;
/// Physical distance estimate at vertices, mid-edges and facet interiors.
pub fn sampled_error<F: ScalarField>(mesh: &TriangleMesh, band: &Band<'_, F>) -> Result<f64> {
    measure_wall(mesh, band, None)
}

/// For a continuous strut field, bound each sampled distance by a witnessed
/// sign change. A small gradient at a junction can make a Newton estimate
/// arbitrarily large even when the wall crosses the same sampling cube.
pub fn bracketed_error<F: ScalarField>(
    mesh: &TriangleMesh,
    band: &Band<'_, F>,
    cells: [usize; 3],
) -> Result<f64> {
    let step = std::array::from_fn(|k| (band.bounds[1][k] - band.bounds[0][k]) / cells[k] as f64);
    measure_wall(mesh, band, Some(step))
}

fn crossing<F: ScalarField>(
    band: &Band<'_, F>,
    p: Point,
    level: f64,
    value: f64,
    step: Point,
) -> f64 {
    if value == 0. {
        return 0.;
    }
    let [lo, hi] = band.bounds;
    let opposite = |q| {
        let v = band.field.value(q) - level;
        v.is_finite() && (v == 0. || v.is_sign_positive() != value.is_sign_positive())
    };
    let g = band.gradient(p);
    let scale = 1.25 * value / dot(g, g);
    let mut end = std::array::from_fn(|k| (p[k] - scale * g[k]).clamp(lo[k], hi[k]));
    let distance = |q| crate::norm(sub(q, p));
    let small = step.into_iter().fold(f64::INFINITY, f64::min) * 0.5;
    if scale.is_finite() && distance(end) <= small && opposite(end) {
        return distance(end);
    }
    let base: Point = std::array::from_fn(|k| lo[k] + ((p[k] - lo[k]) / step[k]).floor() * step[k]);
    let mut best = f64::INFINITY;
    for mask in 0..8 {
        let q = std::array::from_fn(|k| {
            (base[k] + if mask & (1 << k) == 0 { 0. } else { step[k] }).clamp(lo[k], hi[k])
        });
        let d = distance(q);
        if d < best && opposite(q) {
            end = q;
            best = d;
        }
    }
    if !best.is_finite() {
        for dx in -1..=2 {
            for dy in -1..=2 {
                for dz in -1..=2 {
                    if (0..=1).contains(&dx) && (0..=1).contains(&dy) && (0..=1).contains(&dz) {
                        continue;
                    }
                    let offset = [dx as f64, dy as f64, dz as f64];
                    let q = std::array::from_fn(|k| {
                        (base[k] + offset[k] * step[k]).clamp(lo[k], hi[k])
                    });
                    let d = distance(q);
                    if d < best && opposite(q) {
                        end = q;
                        best = d;
                    }
                }
            }
        }
    }
    if !best.is_finite() {
        return f64::NAN;
    }
    let mut start = p;
    for _ in 0..10 {
        let mid = crate::lerp(start, end, 0.5);
        if opposite(mid) {
            end = mid;
        } else {
            start = mid;
        }
    }
    distance(end)
}

fn measure_wall<F: ScalarField>(
    mesh: &TriangleMesh,
    band: &Band<'_, F>,
    step: Option<Point>,
) -> Result<f64> {
    use rayon::prelude::*;
    band.field.check().map_err(MeshingError::GenerationFailed)?;
    // NaN marks a nonfinite distance; `f64::max` would drop it, so reduce explicitly.
    let worst = |a: f64, b: f64| {
        if a.is_nan() || b.is_nan() {
            f64::NAN
        } else {
            a.max(b)
        }
    };
    let maximum = mesh
        .faces
        .par_iter()
        .zip(&mesh.labels)
        .filter(|&(_, &label)| label < 2)
        .map(|(face, &label)| {
            let p = face.map(|i| mesh.points[i]);
            let level = band.levels[if label == 0 { 1 } else { 0 }];
            let mut maximum = 0f64;
            for sample in [
                p[0],
                p[1],
                p[2],
                std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.),
                std::array::from_fn(|a| (p[0][a] + p[1][a]) * 0.5),
                std::array::from_fn(|a| (p[1][a] + p[2][a]) * 0.5),
                std::array::from_fn(|a| (p[2][a] + p[0][a]) * 0.5),
            ] {
                let value = band.field.value(sample) - level;
                let distance = if !value.is_finite() {
                    return f64::NAN;
                } else if value == 0. {
                    0.
                } else if let Some(step) = step {
                    crossing(band, sample, level, value, step)
                } else {
                    value.abs() / crate::norm(band.gradient(sample))
                };
                if !distance.is_finite() {
                    return f64::NAN;
                }
                maximum = maximum.max(distance);
            }
            maximum
        })
        .reduce(|| 0., worst);
    band.field.check().map_err(MeshingError::GenerationFailed)?;
    if maximum.is_nan() {
        return Err(fail("Nonfinite sampled surface distance"));
    }
    Ok(maximum)
}
fn fail(message: &str) -> MeshingError {
    MeshingError::GenerationFailed(message.into())
}
/// Freudenthal lattice edge directions: three axes, three face diagonals and the body
/// diagonal, each from the lower grid node.
const STEPS: [[usize; 3]; 7] = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 1, 0],
    [1, 0, 1],
    [0, 1, 1],
    [1, 1, 1],
];

enum Root {
    Node(usize),
    Point(Point),
}

/// Level crossings on the sampling lattice. Every crossing is solved once, in
/// parallel, before triangulation, so slabs of cubes can be triangulated
/// independently and the vertex numbering does not depend on scheduling.
struct Lattice<'a, 'b, F: ScalarField> {
    band: &'a Band<'b, F>,
    n: [usize; 3],
    linear: bool,
    offsets: [usize; 7],
    grid: Vec<Point>,
    values: Vec<f64>,
    /// Crossing lattice edges `(lower node, direction, label)`, sorted.
    keys: Vec<(usize, u8, u8)>,
    key_vertex: Vec<usize>,
    node_vertex: Vec<usize>,
    points: Vec<Point>,
}

type Faces = Vec<([usize; 3], u8)>;

impl<F: ScalarField> Lattice<'_, '_, F> {
    fn level(&self, label: u8) -> f64 {
        self.band.levels[if label == 0 { 1 } else { 0 }]
    }

    fn solve(&self, a: usize, b: usize, label: u8) -> Result<Root> {
        let level = self.level(label);
        let va = self.values[a] - level;
        let vb = self.values[b] - level;
        if va == 0.0 {
            return Ok(Root::Node(a));
        }
        if vb == 0.0 {
            return Ok(Root::Node(b));
        }
        if va.signum() == vb.signum() {
            return Err(fail("No bracket on surface edge"));
        }
        if self.linear {
            return Ok(Root::Point(crate::lerp(
                self.grid[a],
                self.grid[b],
                va / (va - vb),
            )));
        }
        let mut lo = 0.;
        let mut hi = 1.;
        let mut flo = va;
        let mut fhi = vb;
        let value_scale = va
            .abs()
            .max(vb.abs())
            .max(level.abs())
            .max(f64::MIN_POSITIVE);
        let tolerance = 64. * f64::EPSILON * value_scale;
        let mut root = None;
        // Secant interpolation converges quickly on resolved smooth edges.
        // Periodic bisection prevents an endpoint from stalling. A bounded
        // bisection fallback retains the original bracket-resolution guarantee.
        for iteration in 0..52 {
            let secant = lo - flo * (hi - lo) / (fhi - flo);
            let t = if iteration >= 12
                || iteration % 4 == 3
                || !secant.is_finite()
                || secant <= lo
                || secant >= hi
            {
                (lo + hi) * 0.5
            } else {
                secant
            };
            let p = std::array::from_fn(|k| self.grid[a][k] * (1. - t) + self.grid[b][k] * t);
            let v = self.band.field.value(p) - level;
            if !v.is_finite() {
                return Err(fail("Non-finite field during edge solve"));
            }
            if v.abs() <= tolerance {
                root = Some(t);
                break;
            }
            if v.signum() == va.signum() {
                lo = t;
                flo = v;
            } else {
                hi = t;
                fhi = v;
            }
        }
        let t = root.unwrap_or((lo + hi) * 0.5);
        Ok(Root::Point(std::array::from_fn(|k| {
            self.grid[a][k] * (1. - t) + self.grid[b][k] * t
        })))
    }

    fn node(&self, id: usize) -> Result<usize> {
        match self.node_vertex[id] {
            usize::MAX => Err(fail("Unassigned lattice vertex")),
            v => Ok(v),
        }
    }

    fn vertex(&self, a: usize, b: usize, label: u8) -> Result<usize> {
        let (a, b) = if a < b { (a, b) } else { (b, a) };
        let direction = self
            .offsets
            .iter()
            .position(|&o| o == b - a)
            .ok_or_else(|| fail("Invalid lattice edge"))?;
        if let Ok(i) = self.keys.binary_search(&(a, direction as u8, label)) {
            return Ok(self.key_vertex[i]);
        }
        // Clipping treats a node exactly on the level as inside; it is its own root.
        let level = self.level(label);
        if self.values[a] == level {
            return self.node(a);
        }
        if self.values[b] == level {
            return self.node(b);
        }
        Err(fail("No bracket on surface edge"))
    }

    fn polygon(
        &self,
        mut ids: Vec<usize>,
        label: u8,
        normal: Option<Point>,
        out: &mut Faces,
    ) -> Result<()> {
        ids.sort_unstable();
        ids.dedup();
        if ids.len() < 3 {
            return Ok(());
        }
        let center = std::array::from_fn(|k| {
            ids.iter().map(|&i| self.points[i][k]).sum::<f64>() / ids.len() as f64
        });
        let normal = normal.unwrap_or_else(|| self.band.normal(center, label));
        let axis = sub(self.points[ids[0]], center);
        let perpendicular = cross(normal, axis);
        ids.sort_by(|&a, &b| {
            let a = sub(self.points[a], center);
            let b = sub(self.points[b], center);
            dot(a, perpendicular)
                .atan2(dot(a, axis))
                .total_cmp(&dot(b, perpendicular).atan2(dot(b, axis)))
        });
        // Choose the fan with the best worst triangle, avoiding a fixed diagonal bias.
        let mut best = None;
        for start in 0..ids.len() {
            let mut faces = Vec::new();
            let mut worst = f64::INFINITY;
            for j in 1..ids.len() - 1 {
                let face = [
                    ids[start],
                    ids[(start + j) % ids.len()],
                    ids[(start + j + 1) % ids.len()],
                ];
                let [a, b, c] = face.map(|i| self.points[i]);
                // A polygon spans one lattice tetrahedron, so its centre normal serves
                // every candidate triangle.
                let e = sub(b, a);
                let d = sub(c, a);
                let edge = sub(c, b);
                let score = dot(cross(e, d), normal) / (dot(e, e) + dot(d, d) + dot(edge, edge));
                worst = worst.min(score);
                faces.push(face);
            }
            if best.as_ref().is_none_or(|(score, _)| worst > *score) {
                best = Some((worst, faces))
            }
        }
        let (score, faces) = best.unwrap();
        if score <= 0. {
            return Err(fail("Inverted triangle after analytic edge intersection"));
        }
        out.extend(faces.into_iter().map(|face| (face, label)));
        Ok(())
    }

    fn cap(&self, face: [usize; 3], label: u8, out: &mut Faces) -> Result<()> {
        // Each clipped point retains its original grid-edge support so both
        // implicit walls and clipping caps share exactly the same vertex IDs.
        let mut poly = face.map(|id| ([id, id], self.values[id], None)).to_vec();
        for wall in [1u8, 0] {
            let level = self.level(wall);
            let inside = |v: f64| if wall == 0 { v <= level } else { v >= level };
            let mut next = Vec::new();
            for j in 0..poly.len() {
                let a = poly[j];
                let b = poly[(j + 1) % poly.len()];
                if inside(a.1) {
                    next.push(a)
                }
                if inside(a.1) != inside(b.1) {
                    let mut support = vec![a.0[0], a.0[1], b.0[0], b.0[1]];
                    support.sort_unstable();
                    support.dedup();
                    if support.len() != 2 {
                        return Err(fail("Invalid clipping edge support"));
                    }
                    let id = self.vertex(support[0], support[1], wall)?;
                    next.push(([support[0], support[1]], level, Some(id)));
                }
            }
            poly = next;
        }
        let ids = poly
            .into_iter()
            .map(|(support, _, id)| id.map_or_else(|| self.node(support[0]), Ok))
            .collect::<Result<Vec<_>>>()?;
        self.polygon(ids, label, None, out)
    }

    /// Triangles of one slab of cubes.
    fn slab(&self, z: usize) -> Result<Faces> {
        let n = self.n;
        let cells = n.map(|v| v - 1);
        let stride = [1, n[0], n[0] * n[1]];
        let h: Point = std::array::from_fn(|k| {
            (self.band.bounds[1][k] - self.band.bounds[0][k]) / cells[k] as f64
        });
        let mut out = Vec::new();
        for y in 0..cells[1] {
            for x in 0..cells[0] {
                let base = x + n[0] * (y + n[1] * z);
                for perm in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let tet = [
                        base,
                        base + stride[perm[0]],
                        base + stride[perm[0]] + stride[perm[1]],
                        base + 1 + stride[1] + stride[2],
                    ];
                    for label in 0..2 {
                        let level = self.level(label);
                        if !level.is_finite() {
                            continue;
                        }
                        let mut ids = Vec::new();
                        for i in 0..4 {
                            for j in i + 1..4 {
                                if (self.values[tet[i]] < level) != (self.values[tet[j]] < level) {
                                    ids.push(self.vertex(tet[i], tet[j], label)?)
                                }
                            }
                        }
                        if ids.is_empty() {
                            continue;
                        }
                        // The tetrahedron's edges step along `perm` one axis at a time,
                        // so the linear interpolant's gradient needs no field evaluation.
                        let mut g = [0.; 3];
                        for (k, &axis) in perm.iter().enumerate() {
                            g[axis] = (self.values[tet[k + 1]] - self.values[tet[k]]) / h[axis];
                        }
                        let length = crate::norm(g);
                        let sign = if label == 0 { 1. } else { -1. };
                        let normal = (length > 0.).then(|| g.map(|v| sign * v / length));
                        self.polygon(ids, label, normal, &mut out)?;
                    }
                    // Only cubes touching the box can hold cap faces.
                    if ![x, y, z]
                        .iter()
                        .enumerate()
                        .any(|(k, &c)| c == 0 || c == cells[k] - 1)
                    {
                        continue;
                    }
                    for omit in 0..4 {
                        let mut face = [0; 3];
                        for (slot, j) in (0..4).filter(|&j| j != omit).enumerate() {
                            face[slot] = tet[j];
                        }
                        for label in 2..8 {
                            let axis = (label - 2) / 2;
                            let boundary_index = if (label - 2) % 2 == 0 { 0 } else { cells[axis] };
                            if face
                                .iter()
                                .all(|&i| (i / stride[axis]) % n[axis] == boundary_index)
                            {
                                self.cap(face, label as u8, &mut out)?;
                            }
                        }
                    }
                }
            }
        }
        Ok(out)
    }
}

pub fn extract<F: ScalarField>(band: &Band<'_, F>, cells: usize) -> Result<TriangleMesh> {
    extract_grid(band, [cells; 3], false)
}

/// Direct extraction with independent interval counts. Linear interpolation
/// retains the affine cut in each sampling tetrahedron for nonsmooth fields.
pub fn extract_grid<F: ScalarField>(
    band: &Band<'_, F>,
    cells: [usize; 3],
    linear: bool,
) -> Result<TriangleMesh> {
    use rayon::prelude::*;
    band.validate()?;
    if cells.iter().any(|n| !(4..=512).contains(n))
        || cells.iter().product::<usize>() > 3 * 128_usize.pow(3)
    {
        return Err(MeshingError::InvalidOptions(
            "Surface cells must be in 4..=512 per axis with at most 6291456 boxes".into(),
        ));
    }
    let n = cells.map(|v| v + 1);
    let count = n.iter().product::<usize>();
    let index = |i: usize| [i % n[0], (i / n[0]) % n[1], i / (n[0] * n[1])];
    let grid: Vec<Point> = (0..count)
        .map(|i| {
            let c = index(i);
            std::array::from_fn(|k| {
                band.bounds[0][k]
                    + (band.bounds[1][k] - band.bounds[0][k]) * c[k] as f64 / cells[k] as f64
            })
        })
        .collect();
    let mut values: Vec<f64> = if band.field.prefers_batches() {
        band.field.values(&grid)
    } else {
        grid.par_iter().map(|&p| band.field.value(p)).collect()
    };
    band.field.check().map_err(MeshingError::GenerationFailed)?;
    if values.iter().any(|v| !v.is_finite()) {
        return Err(fail("Non-finite sampled field"));
    }
    // A zero iso-value has no relative scale of its own. Use the sampled
    // field range so near-zero cancellation ties share one lattice vertex.
    // The tolerance scales with the field, preserving positive rescaling.
    let value_scale = values
        .iter()
        .copied()
        .map(f64::abs)
        .chain(
            band.levels
                .iter()
                .copied()
                .filter(|v| v.is_finite())
                .map(f64::abs),
        )
        .fold(f64::MIN_POSITIVE, f64::max);
    for value in &mut values {
        for &level in &band.levels {
            if level.is_finite() && (*value - level).abs() <= 64. * f64::EPSILON * value_scale {
                *value = level;
            }
        }
    }
    let offsets = STEPS.map(|s| s[0] + n[0] * s[1] + n[0] * n[1] * s[2]);
    let mut lattice = Lattice {
        band,
        n,
        linear,
        offsets,
        grid,
        values,
        keys: Vec::new(),
        key_vertex: Vec::new(),
        node_vertex: Vec::new(),
        points: Vec::new(),
    };
    let level = |label: u8| band.levels[if label == 0 { 1 } else { 0 }];
    lattice.keys = (0..count)
        .into_par_iter()
        .flat_map_iter(|a| {
            let c = index(a);
            let values = &lattice.values;
            STEPS
                .iter()
                .enumerate()
                .filter(move |(_, s)| (0..3).all(|k| c[k] + s[k] < n[k]))
                .flat_map(move |(d, _)| {
                    let b = a + offsets[d];
                    (0..2u8).filter_map(move |label| {
                        let level = level(label);
                        (level.is_finite() && (values[a] < level) != (values[b] < level))
                            .then_some((a, d as u8, label))
                    })
                })
        })
        .collect();
    let roots = lattice
        .keys
        .par_iter()
        .map(|&(a, d, label)| lattice.solve(a, a + offsets[d as usize], label))
        .collect::<Result<Vec<_>>>()?;
    band.field.check().map_err(MeshingError::GenerationFailed)?;
    // Nodes become vertices when a cap keeps them or they lie exactly on a level.
    // Unused ones are dropped after triangulation.
    lattice.node_vertex = vec![usize::MAX; count];
    for id in 0..count {
        let v = lattice.values[id];
        let on_box = index(id)
            .iter()
            .enumerate()
            .any(|(k, &c)| c == 0 || c == cells[k]);
        let inside = v >= band.levels[0] && v <= band.levels[1];
        if (on_box && inside) || band.levels.iter().any(|&l| l.is_finite() && v == l) {
            lattice.node_vertex[id] = lattice.points.len();
            lattice.points.push(lattice.grid[id]);
        }
    }
    lattice.key_vertex = roots
        .into_iter()
        .map(|root| match root {
            Root::Node(id) => lattice.node_vertex[id],
            Root::Point(p) => {
                lattice.points.push(p);
                lattice.points.len() - 1
            }
        })
        .collect();
    let slabs = (0..cells[2])
        .into_par_iter()
        .map(|z| lattice.slab(z))
        .collect::<Result<Vec<_>>>()?;
    // Compact to the referenced vertices, keeping their order.
    let mut map = vec![usize::MAX; lattice.points.len()];
    let mut mesh = TriangleMesh {
        points: Vec::new(),
        faces: Vec::new(),
        labels: Vec::new(),
    };
    for (face, label) in slabs.into_iter().flatten() {
        for &v in &face {
            if map[v] == usize::MAX {
                map[v] = 0;
            }
        }
        mesh.faces.push(face);
        mesh.labels.push(label);
    }
    for (v, m) in map.iter_mut().enumerate() {
        if *m == 0 {
            *m = mesh.points.len();
            mesh.points.push(lattice.points[v]);
        }
    }
    for face in &mut mesh.faces {
        *face = face.map(|v| map[v]);
    }
    // Avoid a silent success for unresolved or empty geometry in the benchmark.
    if mesh.faces.is_empty() {
        return Err(fail("No resolved triangle surface"));
    }
    band.field.check().map_err(MeshingError::GenerationFailed)?;
    Ok(mesh)
}

/// Constrained neighbor averaging with local orientation checks. Connectivity
/// stays fixed; a rejected move leaves the original vertex unchanged.
pub fn smooth<F: ScalarField>(
    mesh: &mut TriangleMesh,
    band: &Band<'_, F>,
    iterations: usize,
) -> Result<()> {
    smooth_impl(mesh, band, iterations, false)
}

fn shape<F: ScalarField>(points: [Point; 3], label: u8, band: &Band<'_, F>) -> f64 {
    let [a, b, c] = points;
    let e = sub(b, a);
    let d = sub(c, a);
    let other = sub(c, b);
    let normal = band.normal(std::array::from_fn(|k| (a[k] + b[k] + c[k]) / 3.0), label);
    2.0 * 3.0f64.sqrt() * dot(cross(e, d), normal)
        / (dot(e, e) + dot(d, d) + dot(other, other)).max(1e-300)
}

/// Collapse short sliver edges and improve patch connectivity without adding nodes.
/// Local flips improve the worst triangle shape, or reduce excess valence while
/// preserving a shape floor. Constrained relaxation then preserves weak cells.
pub fn improve<F: ScalarField>(
    mesh: &mut TriangleMesh,
    band: &Band<'_, F>,
    rounds: usize,
) -> Result<usize> {
    smooth_impl(mesh, band, 0, true)?;
    let mut edits = 0;
    for _ in 0..rounds {
        collapse_slivers(mesh, band)?;
        let mut edges = std::collections::BTreeMap::<(usize, usize), Vec<(usize, usize)>>::new();
        let mut degree = vec![0i32; mesh.points.len()];
        for (fi, f) in mesh.faces.iter().enumerate() {
            for j in 0..3 {
                let a = f[j];
                let b = f[(j + 1) % 3];
                edges.entry((a.min(b), a.max(b))).or_default().push((fi, j));
            }
        }
        for &(a, b) in edges.keys() {
            degree[a] += 1;
            degree[b] += 1;
        }
        let mut touched = vec![false; mesh.points.len()];
        for (&(a, b), adjacent) in &edges {
            if adjacent.len() != 2 {
                return Err(fail("Expected closed triangle mesh"));
            }
            let (fi, j) = adjacent[0];
            let (gi, k) = adjacent[1];
            if mesh.labels[fi] != mesh.labels[gi] {
                continue;
            }
            let f = mesh.faces[fi];
            let g = mesh.faces[gi];
            let u = f[j];
            let v = f[(j + 1) % 3];
            let c = f[(j + 2) % 3];
            let d = g[(k + 2) % 3];
            if [a, b, c, d].iter().any(|&i| touched[i])
                || c == d
                || edges.contains_key(&(c.min(d), c.max(d)))
            {
                continue;
            }
            let next = [[c, d, v], [d, c, u]];
            let before = shape(f.map(|i| mesh.points[i]), mesh.labels[fi], band).min(shape(
                g.map(|i| mesh.points[i]),
                mesh.labels[gi],
                band,
            ));
            let after = next
                .iter()
                .map(|f| shape(f.map(|i| mesh.points[i]), mesh.labels[fi], band))
                .fold(f64::INFINITY, f64::min);
            let gain = [a, b, c, d]
                .iter()
                .map(|&i| (degree[i] - 6).pow(2))
                .sum::<i32>()
                - [(a, -1), (b, -1), (c, 1), (d, 1)]
                    .iter()
                    .map(|&(i, delta)| (degree[i] + delta - 6).pow(2))
                    .sum::<i32>();
            if after > before + 0.01 || (gain > 0 && after >= before.max(0.5)) {
                mesh.faces[fi] = next[0];
                mesh.faces[gi] = next[1];
                for i in [a, b, c, d] {
                    touched[i] = true;
                }
                edits += 1;
            }
        }
        smooth_impl(mesh, band, 2, true)?;
    }
    Ok(edits)
}

/// Redistribute existing feature vertices using only their two curve neighbours.
/// Triple intersections stay fixed. Projection and a local shape floor protect
/// both incident patches; connectivity and the number of vertices are unchanged.
pub fn redistribute_features<F: ScalarField>(
    mesh: &mut TriangleMesh,
    band: &Band<'_, F>,
    passes: usize,
) -> Result<usize> {
    smooth_impl(mesh, band, 0, true)?;
    if passes == 0 {
        return Ok(0);
    }
    let mut incident = vec![Vec::new(); mesh.points.len()];
    let mut masks = vec![0u8; mesh.points.len()];
    let mut edges = std::collections::BTreeMap::<(usize, usize), u8>::new();
    for (fi, f) in mesh.faces.iter().enumerate() {
        for j in 0..3 {
            incident[f[j]].push(fi);
            masks[f[j]] |= 1 << mesh.labels[fi];
            let (a, b) = (f[j], f[(j + 1) % 3]);
            *edges.entry((a.min(b), a.max(b))).or_default() |= 1 << mesh.labels[fi];
        }
    }
    let mut neighbors = vec![Vec::new(); mesh.points.len()];
    for ((a, b), mask) in edges {
        if mask.count_ones() == 2 {
            neighbors[a].push(b);
            neighbors[b].push(a);
        }
    }
    let length = |a: Point, b: Point| {
        let d = sub(a, b);
        dot(d, d).sqrt()
    };
    let mut moved = 0;
    for _ in 0..passes {
        let mut changed = false;
        for i in 0..mesh.points.len() {
            if masks[i].count_ones() != 2 || neighbors[i].len() != 2 {
                continue;
            }
            let a = mesh.points[neighbors[i][0]];
            let b = mesh.points[neighbors[i][1]];
            let old = mesh.points[i];
            let before = (length(old, a) - length(old, b)).abs();
            let floor = incident[i]
                .iter()
                .map(|&fi| {
                    shape(
                        mesh.faces[fi].map(|v| mesh.points[v]),
                        mesh.labels[fi],
                        band,
                    )
                })
                .fold(0.45, f64::min);
            let target: Point = std::array::from_fn(|k| 0.5 * (a[k] + b[k]));
            for attempt in 0..10 {
                let weight = 0.5f64.powi(attempt);
                let trial = std::array::from_fn(|k| old[k] + weight * (target[k] - old[k]));
                let Ok(trial) = band.project(trial, masks[i]) else {
                    continue;
                };
                let value = band.field.value(trial);
                if masks[i] & 3 == 0 && (value < band.levels[0] || value > band.levels[1]) {
                    continue;
                }
                if (length(trial, a) - length(trial, b)).abs() >= before * 0.999 {
                    continue;
                }
                if incident[i].iter().all(|&fi| {
                    shape(
                        mesh.faces[fi].map(|v| if v == i { trial } else { mesh.points[v] }),
                        mesh.labels[fi],
                        band,
                    ) >= floor.max(1e-10)
                }) {
                    mesh.points[i] = trial;
                    moved += 1;
                    changed = true;
                    break;
                }
            }
        }
        if !changed {
            break;
        }
    }
    band.field.check().map_err(MeshingError::GenerationFailed)?;
    Ok(moved)
}

/// Optimize the weak triangle patches while holding analytic feature constraints.
/// Numerical local derivatives keep this research objective independent of the
/// field's optional gradient and never alter connectivity.
pub fn polish<F: ScalarField>(
    mesh: &mut TriangleMesh,
    band: &Band<'_, F>,
    passes: usize,
) -> Result<()> {
    smooth_impl(mesh, band, 0, true)?;
    let mut incident = vec![Vec::new(); mesh.points.len()];
    let mut masks = vec![0u8; mesh.points.len()];
    for (fi, f) in mesh.faces.iter().enumerate() {
        for &v in f {
            incident[v].push(fi);
            masks[v] |= 1 << mesh.labels[fi];
        }
    }
    for _ in 0..passes {
        let mut moved = 0;
        for i in 0..mesh.points.len() {
            if incident[i].is_empty() {
                continue;
            }
            let old = mesh.points[i];
            let eval = |candidate: Point| {
                let mut loss = 0.0;
                let mut worst = 1.0f64;
                for &fi in &incident[i] {
                    let q = shape(
                        mesh.faces[fi].map(|v| if v == i { candidate } else { mesh.points[v] }),
                        mesh.labels[fi],
                        band,
                    );
                    if q <= 0.0 || !q.is_finite() {
                        return (f64::INFINITY, q);
                    }
                    worst = worst.min(q);
                    loss += -q.ln() + 100.0 * (0.75 - q).max(0.0).powi(2);
                }
                (loss, worst)
            };
            let (before, worst) = eval(old);
            if worst >= 0.76 {
                continue;
            }
            let edge = incident[i]
                .iter()
                .flat_map(|&fi| mesh.faces[fi])
                .filter(|&v| v != i)
                .map(|v| {
                    let d = sub(mesh.points[v], old);
                    dot(d, d).sqrt()
                })
                .sum::<f64>()
                / (2 * incident[i].len()) as f64;
            let h = edge * 1e-4;
            let gradient: Point = std::array::from_fn(|k| {
                let mut a = old;
                let mut b = old;
                a[k] += h;
                b[k] -= h;
                (eval(a).0 - eval(b).0) / (2.0 * h)
            });
            let length = dot(gradient, gradient).sqrt();
            if !length.is_finite() || length < 1e-14 {
                continue;
            }
            for attempt in 0..16 {
                let step = 0.2 * edge / length * 0.5f64.powi(attempt);
                let candidate = std::array::from_fn(|k| old[k] - step * gradient[k]);
                let Ok(candidate) = band.project(candidate, masks[i]) else {
                    continue;
                };
                let value = band.field.value(candidate);
                if masks[i] & 3 == 0 && (value < band.levels[0] || value > band.levels[1]) {
                    continue;
                }
                let (loss, next_worst) = eval(candidate);
                if loss < before - 1e-12 && next_worst >= worst.min(0.65) - 1e-12 {
                    mesh.points[i] = candidate;
                    moved += 1;
                    break;
                }
            }
        }
        if moved == 0 {
            break;
        }
    }
    band.field.check().map_err(MeshingError::GenerationFailed)
}

fn collapse_slivers<F: ScalarField>(mesh: &mut TriangleMesh, band: &Band<'_, F>) -> Result<()> {
    use std::collections::{BTreeMap, BTreeSet};
    let mut edges = BTreeMap::<(usize, usize), Vec<usize>>::new();
    let mut adjacent = vec![BTreeSet::new(); mesh.points.len()];
    let mut incident = vec![Vec::new(); mesh.points.len()];
    let mut masks = vec![0u8; mesh.points.len()];
    let scores: Vec<_> = mesh
        .faces
        .iter()
        .zip(&mesh.labels)
        .map(|(f, &l)| shape(f.map(|i| mesh.points[i]), l, band))
        .collect();
    for (fi, f) in mesh.faces.iter().enumerate() {
        for j in 0..3 {
            let a = f[j];
            let b = f[(j + 1) % 3];
            edges.entry((a.min(b), a.max(b))).or_default().push(fi);
            adjacent[a].insert(b);
            adjacent[b].insert(a);
            incident[a].push(fi);
            masks[a] |= 1 << mesh.labels[fi];
        }
    }
    let length = |a: usize, b: usize| {
        let d = sub(mesh.points[a], mesh.points[b]);
        dot(d, d)
    };
    let mean = edges.keys().map(|&(a, b)| length(a, b)).sum::<f64>() / edges.len() as f64;
    let mut candidates: Vec<_> = edges
        .iter()
        .filter(|((a, b), faces)| {
            length(*a, *b) < 0.36 * mean && faces.iter().any(|&i| scores[i] < 0.4)
        })
        .map(|(&edge, _)| edge)
        .collect();
    candidates.sort_by(|&(a, b), &(c, d)| length(a, b).total_cmp(&length(c, d)));
    let mut touched = vec![false; mesh.points.len()];
    let mut removed = vec![false; mesh.faces.len()];
    for (a, b) in candidates {
        if touched[a] || touched[b] {
            continue;
        }
        let shared = &edges[&(a, b)];
        if shared.len() != 2 {
            continue;
        }
        let opposite: BTreeSet<_> = shared
            .iter()
            .flat_map(|&fi| mesh.faces[fi])
            .filter(|&v| v != a && v != b)
            .collect();
        if adjacent[a]
            .intersection(&adjacent[b])
            .copied()
            .collect::<BTreeSet<_>>()
            != opposite
        {
            continue;
        }
        let mut best = None;
        for (keep, remove) in [(a, b), (b, a)] {
            if masks[keep] | masks[remove] != masks[keep] {
                continue;
            }
            let mut minimum = f64::INFINITY;
            let mut valid = true;
            for &fi in &incident[remove] {
                if shared.contains(&fi) {
                    continue;
                }
                let next = mesh.faces[fi].map(|v| if v == remove { keep } else { v });
                let score = shape(next.map(|v| mesh.points[v]), mesh.labels[fi], band);
                if score < scores[fi].clamp(0.05, 0.3) {
                    valid = false;
                    break;
                }
                minimum = minimum.min(score);
            }
            if valid && best.is_none_or(|(_, _, q)| minimum > q) {
                best = Some((keep, remove, minimum))
            }
        }
        if let Some((keep, remove, _)) = best {
            for &fi in shared {
                removed[fi] = true
            }
            for &fi in &incident[remove] {
                mesh.faces[fi] = mesh.faces[fi].map(|v| if v == remove { keep } else { v })
            }
            for &v in adjacent[a].iter().chain(&adjacent[b]) {
                touched[v] = true
            }
            touched[a] = true;
            touched[b] = true;
        }
    }
    let mut index = 0;
    mesh.faces.retain(|_| {
        let retain = !removed[index];
        index += 1;
        retain
    });
    let mut index = 0;
    mesh.labels.retain(|_| {
        let retain = !removed[index];
        index += 1;
        retain
    });
    let mut mapping = vec![usize::MAX; mesh.points.len()];
    let mut points = Vec::new();
    for f in &mut mesh.faces {
        for v in f {
            if mapping[*v] == usize::MAX {
                mapping[*v] = points.len();
                points.push(mesh.points[*v])
            }
            *v = mapping[*v];
        }
    }
    mesh.points = points;
    Ok(())
}

fn smooth_impl<F: ScalarField>(
    mesh: &mut TriangleMesh,
    band: &Band<'_, F>,
    iterations: usize,
    guard_quality: bool,
) -> Result<()> {
    band.validate()?;
    if mesh.faces.len() != mesh.labels.len()
        || mesh.labels.iter().any(|&label| label > 7)
        || mesh.points.iter().flatten().any(|v| !v.is_finite())
        || mesh.faces.iter().any(|f| {
            f.iter().any(|&v| v >= mesh.points.len())
                || f[0] == f[1]
                || f[1] == f[2]
                || f[0] == f[2]
        })
    {
        return Err(MeshingError::InvalidOptions("Invalid triangle mesh".into()));
    }
    let mut neighbors = vec![Vec::new(); mesh.points.len()];
    let mut incident = vec![Vec::new(); mesh.points.len()];
    let mut masks = vec![0u8; mesh.points.len()];
    for (i, face) in mesh.faces.iter().enumerate() {
        for &a in face {
            incident[a].push(i);
            masks[a] |= 1 << mesh.labels[i];
            for &b in face {
                if a != b {
                    neighbors[a].push(b)
                }
            }
        }
    }
    for adjacent in &mut neighbors {
        adjacent.sort_unstable();
        adjacent.dedup()
    }
    if masks
        .iter()
        .any(|&m| m & 3 == 3 || m & 12 == 12 || m & 48 == 48 || m & 192 == 192)
    {
        return Err(fail("Incompatible vertex constraints"));
    }
    for _ in 0..iterations {
        for i in 0..mesh.points.len() {
            if neighbors[i].is_empty() {
                continue;
            }
            let old = mesh.points[i];
            let floor = if guard_quality {
                incident[i]
                    .iter()
                    .map(|&fi| {
                        shape(
                            mesh.faces[fi].map(|j| mesh.points[j]),
                            mesh.labels[fi],
                            band,
                        )
                    })
                    .fold(0.5, f64::min)
            } else {
                0.0
            };
            let target: Point = std::array::from_fn(|k| {
                neighbors[i].iter().map(|&j| mesh.points[j][k]).sum::<f64>()
                    / neighbors[i].len() as f64
            });
            for step in 0..8 {
                let weight = 0.5f64.powi(step + 1);
                let candidate = std::array::from_fn(|k| old[k] + weight * (target[k] - old[k]));
                let Ok(candidate) = band.project(candidate, masks[i]) else {
                    continue;
                };
                if masks[i] & 3 == 0 {
                    let value = band.field.value(candidate);
                    if !value.is_finite() || value < band.levels[0] || value > band.levels[1] {
                        continue;
                    }
                }
                let valid = incident[i].iter().all(|&fi| {
                    let [a, b, c] =
                        mesh.faces[fi].map(|j| if j == i { candidate } else { mesh.points[j] });
                    let n = band.normal(
                        std::array::from_fn(|k| (a[k] + b[k] + c[k]) / 3.),
                        mesh.labels[fi],
                    );
                    let e = sub(b, a);
                    let d = sub(c, a);
                    dot(cross(e, d), n) > 1e-10 * (dot(e, e) + dot(d, d))
                        && (!guard_quality
                            || shape([a, b, c], mesh.labels[fi], band) >= floor - 1e-12)
                });
                if valid {
                    mesh.points[i] = candidate;
                    break;
                }
            }
        }
    }
    band.field.check().map_err(MeshingError::GenerationFailed)
}

fn geom_normal(p: [Point; 3]) -> Point {
    cross(sub(p[1], p[0]), sub(p[2], p[0]))
}

fn geom_shape(p: [Point; 3]) -> f64 {
    let e = sub(p[1], p[0]);
    let d = sub(p[2], p[0]);
    let o = sub(p[2], p[1]);
    let n = cross(e, d);
    2. * 3f64.sqrt() * dot(n, n).sqrt() / (dot(e, e) + dot(d, d) + dot(o, o)).max(1e-300)
}

struct PeriodicGroups {
    group: Vec<usize>,
    members: Vec<Vec<usize>>,
    axis_mask: Vec<u8>,
}

fn build_periodic_groups(
    mesh: &TriangleMesh,
    bounds: [Point; 2],
    axes: [bool; 3],
) -> Result<PeriodicGroups> {
    let n = mesh.points.len();
    let mut parent: Vec<usize> = (0..n).collect();
    let mut axis_mask = vec![0u8; n];
    if axes.contains(&true) {
        let pairs = mesh.pairs(bounds, axes)?;
        let find = |parent: &mut [usize], mut x: usize| {
            while parent[x] != x {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            x
        };
        for (axis, list) in pairs.iter().enumerate() {
            let bit = 1u8 << axis;
            for &[lo, hi] in list {
                axis_mask[lo] |= bit;
                axis_mask[hi] |= bit;
                let ra = find(&mut parent, lo);
                let rb = find(&mut parent, hi);
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb);
                }
            }
        }
        for i in 0..n {
            let r = find(&mut parent, i);
            parent[i] = r;
        }
    }
    let mut group = vec![0usize; n];
    let mut root_to_group = vec![usize::MAX; n];
    let mut members: Vec<Vec<usize>> = Vec::new();
    for (i, &r) in parent.iter().enumerate() {
        let g = if root_to_group[r] == usize::MAX {
            let id = members.len();
            root_to_group[r] = id;
            members.push(Vec::new());
            id
        } else {
            root_to_group[r]
        };
        group[i] = g;
        members[g].push(i);
    }
    Ok(PeriodicGroups {
        group,
        members,
        axis_mask,
    })
}

fn build_csr(faces: &[[usize; 3]], labels: &[u8], n: usize) -> (Vec<usize>, Vec<usize>, Vec<u8>) {
    let mut start = vec![0usize; n + 1];
    let mut masks = vec![0u8; n];
    for (f, &l) in faces.iter().zip(labels) {
        let bit = 1u8 << l;
        for &v in f {
            start[v + 1] += 1;
            masks[v] |= bit;
        }
    }
    for i in 0..n {
        start[i + 1] += start[i];
    }
    let mut fill = start.clone();
    let mut data = vec![0usize; start[n]];
    for (fi, f) in faces.iter().enumerate() {
        for &v in f {
            data[fill[v]] = fi;
            fill[v] += 1;
        }
    }
    (start, data, masks)
}

fn compact_mesh(mesh: &mut TriangleMesh, removed: &[bool]) {
    let mut write = 0;
    for (read, &is_removed) in removed.iter().enumerate() {
        if !is_removed {
            mesh.faces[write] = mesh.faces[read];
            mesh.labels[write] = mesh.labels[read];
            write += 1;
        }
    }
    mesh.faces.truncate(write);
    mesh.labels.truncate(write);
    let mut mapping = vec![usize::MAX; mesh.points.len()];
    let mut points = Vec::new();
    for f in &mut mesh.faces {
        for v in f {
            if mapping[*v] == usize::MAX {
                mapping[*v] = points.len();
                points.push(mesh.points[*v]);
            }
            *v = mapping[*v];
        }
    }
    mesh.points = points;
}

/// Fast, periodic-safe sliver cleanup combining short-edge collapses, patch-interior
/// edge flips, and targeted local smoothing on poor triangles. Vertices on periodic
/// seams are edited in lockstep so opposite caps remain exact translations.
pub fn clean_periodic<F: ScalarField>(
    mesh: &mut TriangleMesh,
    band: &Band<'_, F>,
    axes: [bool; 3],
    rounds: usize,
) -> Result<usize> {
    use rayon::prelude::*;
    band.validate()?;
    if rounds == 0 {
        return Ok(0);
    }
    if axes.contains(&true) {
        mesh.align_caps(band.bounds, axes);
    }
    let threshold = 0.25;
    let mut total_edits = 0;

    for _ in 0..rounds {
        let groups = build_periodic_groups(mesh, band.bounds, axes)?;
        let n = mesh.points.len();
        let (start, vf, masks) = build_csr(&mesh.faces, &mesh.labels, n);
        let scores: Vec<f64> = mesh
            .faces
            .par_iter()
            .map(|f| geom_shape(f.map(|i| mesh.points[i])))
            .collect();

        // Phase 1: periodic-safe short-edge sliver collapses.
        let mut candidates: Vec<(f64, usize, usize)> = Vec::new();
        for (fi, &q) in scores.iter().enumerate() {
            if q >= threshold {
                continue;
            }
            let f = mesh.faces[fi];
            let p = f.map(|i| mesh.points[i]);
            let d01 = sub(p[1], p[0]);
            let d12 = sub(p[2], p[1]);
            let d20 = sub(p[0], p[2]);
            let l01 = dot(d01, d01);
            let l12 = dot(d12, d12);
            let l20 = dot(d20, d20);
            let max_l = l01.max(l12).max(l20);
            for (l, a, b) in [(l01, f[0], f[1]), (l12, f[1], f[2]), (l20, f[2], f[0])] {
                if l < 0.45 * max_l {
                    candidates.push((l, a.min(b), a.max(b)));
                }
            }
        }
        candidates
            .sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
        candidates.dedup_by(|a, b| a.1 == b.1 && a.2 == b.2);

        let mut touched = vec![false; n];
        let mut removed = vec![false; mesh.faces.len()];
        let mut collapses = 0;

        for &(_, a, b) in &candidates {
            if touched[a] || touched[b] || groups.group[a] == groups.group[b] {
                continue;
            }
            let mut best: Option<(f64, Vec<(usize, usize)>)> = None;
            for (keep, remove) in [(a, b), (b, a)] {
                if groups.axis_mask[remove] & !groups.axis_mask[keep] != 0 {
                    continue;
                }
                let dp = sub(mesh.points[keep], mesh.points[remove]);
                let tol = 1e-9 * (1. + crate::norm(dp));
                let mut pairs: Vec<(usize, usize)> = Vec::new();
                if groups.axis_mask[remove] == 0 {
                    pairs.push((keep, remove));
                } else {
                    let r_members = &groups.members[groups.group[remove]];
                    let k_members = &groups.members[groups.group[keep]];
                    let mut ok = true;
                    for &ri in r_members {
                        let target_p = std::array::from_fn(|k| mesh.points[ri][k] + dp[k]);
                        let matched = k_members
                            .iter()
                            .copied()
                            .find(|&ki| crate::norm(sub(mesh.points[ki], target_p)) <= tol);
                        let Some(ki) = matched else {
                            ok = false;
                            break;
                        };
                        pairs.push((ki, ri));
                    }
                    if !ok {
                        continue;
                    }
                }
                let mut valid = true;
                let mut min_after_all = f64::INFINITY;
                for &(ki, ri) in &pairs {
                    if touched[ki] || touched[ri] || masks[ki] | masks[ri] != masks[ki] {
                        valid = false;
                        break;
                    }
                    let r_faces = &vf[start[ri]..start[ri + 1]];
                    let k_faces = &vf[start[ki]..start[ki + 1]];
                    let mut shared = [usize::MAX; 2];
                    let mut n_shared = 0usize;
                    let mut opp = [usize::MAX; 2];
                    for &fi in r_faces {
                        if removed[fi] {
                            continue;
                        }
                        let f = mesh.faces[fi];
                        if f.contains(&ki) {
                            if n_shared >= 2 {
                                valid = false;
                                break;
                            }
                            shared[n_shared] = fi;
                            opp[n_shared] = f.into_iter().find(|&v| v != ki && v != ri).unwrap();
                            n_shared += 1;
                        }
                    }
                    if !valid || n_shared != 2 || opp[0] == opp[1] {
                        valid = false;
                        break;
                    }
                    // Exact 2-manifold link condition: N(ki) ∩ N(ri) == {opp[0], opp[1]}.
                    let mut k_nbrs = Vec::with_capacity(k_faces.len() * 2);
                    for &fi in k_faces {
                        if !removed[fi] {
                            for &v in &mesh.faces[fi] {
                                if v != ki {
                                    k_nbrs.push(v);
                                }
                            }
                        }
                    }
                    let mut common_ok = true;
                    for &fi in r_faces {
                        if removed[fi] {
                            continue;
                        }
                        for &v in &mesh.faces[fi] {
                            if v != ri
                                && v != ki
                                && v != opp[0]
                                && v != opp[1]
                                && k_nbrs.contains(&v)
                            {
                                common_ok = false;
                                break;
                            }
                        }
                        if !common_ok {
                            break;
                        }
                    }
                    if !common_ok {
                        valid = false;
                        break;
                    }
                    let mut worst_before = f64::INFINITY;
                    for &fi in r_faces {
                        if !removed[fi] {
                            worst_before = worst_before.min(scores[fi]);
                        }
                    }
                    let mut worst_after = f64::INFINITY;
                    for &fi in r_faces {
                        if removed[fi] || fi == shared[0] || fi == shared[1] {
                            continue;
                        }
                        let old_f = mesh.faces[fi];
                        let new_f = old_f.map(|v| if v == ri { ki } else { v });
                        if mesh.labels[fi] < 2
                            && (groups.axis_mask[new_f[0]]
                                & groups.axis_mask[new_f[1]]
                                & groups.axis_mask[new_f[2]])
                                != 0
                        {
                            valid = false;
                            break;
                        }
                        let old_p = old_f.map(|v| mesh.points[v]);
                        let new_p = new_f.map(|v| mesh.points[v]);
                        let n_old = geom_normal(old_p);
                        let n_new = geom_normal(new_p);
                        let l_old = crate::norm(n_old);
                        let l_new = crate::norm(n_new);
                        if l_new <= 0. || dot(n_old, n_new) <= 0.25 * l_old * l_new {
                            valid = false;
                            break;
                        }
                        let q_new = geom_shape(new_p);
                        if !q_new.is_finite()
                            || q_new < scores[fi].min(threshold)
                            || q_new <= worst_before
                        {
                            valid = false;
                            break;
                        }
                        worst_after = worst_after.min(q_new);
                    }
                    if !valid || !worst_after.is_finite() {
                        valid = false;
                        break;
                    }
                    min_after_all = min_after_all.min(worst_after);
                }
                if valid && best.as_ref().is_none_or(|(q, _)| min_after_all > *q) {
                    best = Some((min_after_all, pairs));
                }
            }
            let Some((_, pairs)) = best else {
                continue;
            };
            for (ki, ri) in pairs {
                let r_faces = &vf[start[ri]..start[ri + 1]];
                let k_faces = &vf[start[ki]..start[ki + 1]];
                for &fi in r_faces {
                    if removed[fi] {
                        continue;
                    }
                    if mesh.faces[fi].contains(&ki) {
                        removed[fi] = true;
                    } else {
                        mesh.faces[fi] = mesh.faces[fi].map(|v| if v == ri { ki } else { v });
                    }
                    for &v in &mesh.faces[fi] {
                        touched[v] = true;
                    }
                }
                for &fi in k_faces {
                    for &v in &mesh.faces[fi] {
                        touched[v] = true;
                    }
                }
                touched[ki] = true;
                touched[ri] = true;
            }
            collapses += 1;
        }
        if collapses > 0 {
            compact_mesh(mesh, &removed);
            total_edits += collapses;
        }

        // Phase 2: periodic-safe patch-interior edge flips on remaining poor triangles.
        let groups = build_periodic_groups(mesh, band.bounds, axes)?;
        let n = mesh.points.len();
        let (start, vf, _) = build_csr(&mesh.faces, &mesh.labels, n);
        let scores: Vec<f64> = mesh
            .faces
            .par_iter()
            .map(|f| geom_shape(f.map(|i| mesh.points[i])))
            .collect();
        let mut flip_edges: Vec<(usize, usize)> = Vec::new();
        for (fi, &q) in scores.iter().enumerate() {
            if q >= threshold {
                continue;
            }
            let f = mesh.faces[fi];
            for j in 0..3 {
                let (a, b) = (f[j], f[(j + 1) % 3]);
                flip_edges.push((a.min(b), a.max(b)));
            }
        }
        flip_edges.sort_unstable();
        flip_edges.dedup();

        let mut touched = vec![false; n];
        let mut flips = 0;
        for (a, b) in flip_edges {
            if touched[a] || touched[b] || groups.group[a] == groups.group[b] {
                continue;
            }
            let shared_axes = groups.axis_mask[a] & groups.axis_mask[b];
            let mut edge_pairs = Vec::new();
            if shared_axes == 0 {
                edge_pairs.push((a, b));
            } else {
                let dp = sub(mesh.points[b], mesh.points[a]);
                let tol = 1e-9 * (1. + crate::norm(dp));
                let a_members = &groups.members[groups.group[a]];
                let b_members = &groups.members[groups.group[b]];
                let mut ok = true;
                for &ai in a_members {
                    let target_p = std::array::from_fn(|k| mesh.points[ai][k] + dp[k]);
                    let matched = b_members
                        .iter()
                        .copied()
                        .find(|&bi| crate::norm(sub(mesh.points[bi], target_p)) <= tol);
                    if let Some(bi) = matched {
                        edge_pairs.push((ai, bi));
                    } else if groups.axis_mask[ai] == groups.axis_mask[a] {
                        ok = false;
                        break;
                    }
                }
                if !ok || edge_pairs.is_empty() {
                    continue;
                }
            }
            let mut plan = Vec::with_capacity(edge_pairs.len());
            let mut ok = true;
            for &(u0, v0) in &edge_pairs {
                if touched[u0] || touched[v0] {
                    ok = false;
                    break;
                }
                let mut adj = [(usize::MAX, 0usize); 2];
                let mut cnt = 0usize;
                for &fi in &vf[start[u0]..start[u0 + 1]] {
                    let f = mesh.faces[fi];
                    for j in 0..3 {
                        let x = f[j];
                        let y = f[(j + 1) % 3];
                        if (x == u0 && y == v0) || (x == v0 && y == u0) {
                            if cnt >= 2 {
                                ok = false;
                                break;
                            }
                            adj[cnt] = (fi, j);
                            cnt += 1;
                        }
                    }
                }
                if !ok || cnt != 2 {
                    ok = false;
                    break;
                }
                let (fi, j) = adj[0];
                let (gi, k) = adj[1];
                if mesh.labels[fi] != mesh.labels[gi] {
                    ok = false;
                    break;
                }
                let f = mesh.faces[fi];
                let g = mesh.faces[gi];
                let u = f[j];
                let v = f[(j + 1) % 3];
                let c = f[(j + 2) % 3];
                let d = g[(k + 2) % 3];
                if c == d || touched[c] || touched[d] {
                    ok = false;
                    break;
                }
                if vf[start[c]..start[c + 1]]
                    .iter()
                    .any(|&tri| mesh.faces[tri].contains(&d))
                {
                    ok = false;
                    break;
                }
                let next0 = [c, d, v];
                let next1 = [d, c, u];
                if mesh.labels[fi] < 2
                    && ((groups.axis_mask[next0[0]]
                        & groups.axis_mask[next0[1]]
                        & groups.axis_mask[next0[2]])
                        != 0
                        || (groups.axis_mask[next1[0]]
                            & groups.axis_mask[next1[1]]
                            & groups.axis_mask[next1[2]])
                            != 0)
                {
                    ok = false;
                    break;
                }
                let old_n0 = geom_normal(f.map(|i| mesh.points[i]));
                let old_n1 = geom_normal(g.map(|i| mesh.points[i]));
                let avg_n = std::array::from_fn(|m| old_n0[m] + old_n1[m]);
                let avg_l = crate::norm(avg_n);
                let new_n0 = geom_normal(next0.map(|i| mesh.points[i]));
                let new_n1 = geom_normal(next1.map(|i| mesh.points[i]));
                let l0 = crate::norm(new_n0);
                let l1 = crate::norm(new_n1);
                if l0 <= 0.
                    || l1 <= 0.
                    || dot(new_n0, avg_n) <= 0.5 * l0 * avg_l
                    || dot(new_n1, avg_n) <= 0.5 * l1 * avg_l
                {
                    ok = false;
                    break;
                }
                let before = scores[fi].min(scores[gi]);
                let after = geom_shape(next0.map(|i| mesh.points[i]))
                    .min(geom_shape(next1.map(|i| mesh.points[i])));
                if !after.is_finite() || after <= before + 0.02 {
                    ok = false;
                    break;
                }
                plan.push((fi, gi, next0, next1, [u, v, c, d]));
            }
            if !ok {
                continue;
            }
            for (fi, gi, next0, next1, verts) in plan {
                mesh.faces[fi] = next0;
                mesh.faces[gi] = next1;
                for v in verts {
                    touched[v] = true;
                }
            }
            flips += 1;
        }
        total_edits += flips;

        // Phase 3: targeted local smoothing on non-seam vertices touching poor faces.
        let groups = build_periodic_groups(mesh, band.bounds, axes)?;
        let n = mesh.points.len();
        let (start, vf, masks) = build_csr(&mesh.faces, &mesh.labels, n);
        let mut hot = vec![false; n];
        for f in &mesh.faces {
            if geom_shape(f.map(|i| mesh.points[i])) < threshold {
                for &v in f {
                    hot[v] = true;
                }
            }
        }
        let mut moves = 0;
        for i in 0..n {
            if !hot[i] || groups.axis_mask[i] != 0 {
                continue;
            }
            let inc = &vf[start[i]..start[i + 1]];
            if inc.is_empty() {
                continue;
            }
            let old = mesh.points[i];
            let mut sum = [0.; 3];
            let mut cnt = 0usize;
            let mut worst_before = f64::INFINITY;
            for &fi in inc {
                let f = mesh.faces[fi];
                worst_before = worst_before.min(geom_shape(f.map(|v| mesh.points[v])));
                for &v in &f {
                    if v != i {
                        for (s, &coord) in sum.iter_mut().zip(&mesh.points[v]) {
                            *s += coord;
                        }
                        cnt += 1;
                    }
                }
            }
            if worst_before >= threshold || cnt == 0 {
                continue;
            }
            let target_p = sum.map(|x| x / cnt as f64);
            for weight in [0.5, 0.25, 0.125] {
                let trial = std::array::from_fn(|k| old[k] + weight * (target_p[k] - old[k]));
                let Ok(candidate) = band.project(trial, masks[i]) else {
                    continue;
                };
                if masks[i] & 3 == 0 {
                    let value = band.field.value(candidate);
                    if !value.is_finite() || value < band.levels[0] || value > band.levels[1] {
                        continue;
                    }
                }
                let mut worst_after = f64::INFINITY;
                let mut ok = true;
                for &fi in inc {
                    let f = mesh.faces[fi];
                    let old_p = f.map(|v| mesh.points[v]);
                    let new_p = f.map(|v| if v == i { candidate } else { mesh.points[v] });
                    let n_old = geom_normal(old_p);
                    let n_new = geom_normal(new_p);
                    let l_old = crate::norm(n_old);
                    let l_new = crate::norm(n_new);
                    if l_new <= 0. || dot(n_old, n_new) <= 0.25 * l_old * l_new {
                        ok = false;
                        break;
                    }
                    let q = geom_shape(new_p);
                    if !q.is_finite() {
                        ok = false;
                        break;
                    }
                    worst_after = worst_after.min(q);
                }
                if ok && worst_after > worst_before + 1e-4 {
                    mesh.points[i] = candidate;
                    moves += 1;
                    break;
                }
            }
        }
        total_edits += moves;
        if collapses == 0 && flips == 0 && moves == 0 {
            break;
        }
    }
    if axes.contains(&true) {
        mesh.align_caps(band.bounds, axes);
    }
    band.field.check().map_err(MeshingError::GenerationFailed)?;
    Ok(total_edits)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn manifold_check_rejects_open_and_pinched_surfaces() {
        let tetra = |o: usize| {
            [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]].map(|f: [usize; 3]| f.map(|v| v + o))
        };
        let check = |faces: &[[usize; 3]], n: usize| {
            let directed = faces
                .iter()
                .flat_map(|f| [[f[0], f[1]], [f[1], f[2]], [f[2], f[0]]])
                .collect();
            closed_oriented_manifold(faces, directed, n)
        };
        assert!(check(&tetra(0), 4));
        assert!(!check(&tetra(0)[..3], 4));
        // Two tetrahedra sharing vertex 3: every edge is fine, the vertex link is not.
        let mut pinched = tetra(0).to_vec();
        pinched.extend(tetra(3));
        assert!(!check(&pinched, 7));
    }
    fn check<F: ScalarField>(mesh: &TriangleMesh, band: &Band<'_, F>) {
        let mut edges = HashMap::<(usize, usize), (usize, i32)>::new();
        let mut used = vec![false; mesh.points.len()];
        for (face, &label) in mesh.faces.iter().zip(&mesh.labels) {
            let [a, b, c] = face.map(|i| mesh.points[i]);
            let n = band.normal(std::array::from_fn(|k| (a[k] + b[k] + c[k]) / 3.), label);
            assert!(dot(cross(sub(b, a), sub(c, a)), n) > 0.);
            for j in 0..3 {
                let a = face[j];
                let b = face[(j + 1) % 3];
                used[a] = true;
                let item = edges.entry((a.min(b), a.max(b))).or_default();
                item.0 += 1;
                item.1 += if a < b { 1 } else { -1 };
                let p = mesh.points[a];
                if label < 2 {
                    assert!(
                        (band.field.value(p) - band.levels[if label == 0 { 1 } else { 0 }]).abs()
                            < 1e-9
                    )
                } else {
                    assert!(
                        (p[(label as usize - 2) / 2]
                            - band.bounds[(label as usize - 2) % 2][(label as usize - 2) / 2])
                            .abs()
                            < 1e-12
                    )
                }
            }
        }
        assert!(used.into_iter().all(|b| b));
        assert!(edges.values().all(|&e| e == (2, 0)));
    }
    #[test]
    fn zero_level_roundoff_ties_do_not_create_collapsed_sphere_edges() {
        let mut reference: Option<(usize, Vec<Point>)> = None;
        for scale in [1e-12, 1., 1e12] {
            let field = |p: Point| scale * (dot(p, p).sqrt() - 1.);
            let band = Band {
                field: &field,
                bounds: [[-1.2; 3], [1.2; 3]],
                levels: [f64::NEG_INFINITY, 0.],
            };
            let mut mesh = extract(&band, 12).unwrap();
            assert!(validate(&mesh).unwrap().0 > 1e-8);
            if let Some((faces, points)) = &reference {
                assert_eq!(mesh.faces.len(), *faces);
                assert_eq!(mesh.points.len(), points.len());
                for (a, b) in mesh.points.iter().zip(points) {
                    assert!(crate::norm(crate::sub(*a, *b)) < 1e-11);
                }
            } else {
                reference = Some((mesh.faces.len(), mesh.points.clone()));
            }
            smooth(&mut mesh, &band, 10).unwrap();
            improve(&mut mesh, &band, 12).unwrap();
            polish(&mut mesh, &band, 40).unwrap();
            assert!(validate(&mesh).unwrap().0 > 1e-8);
            let volume = validate(&mesh).unwrap().1;
            assert!((volume / (4. * std::f64::consts::PI / 3.) - 1.).abs() < 0.03);
            assert!(sampled_error(&mesh, &band).unwrap() < 0.02);
        }
    }
    #[test]
    fn clipped_sphere_band_stays_closed_after_smoothing() {
        let field = |p: Point| dot(p, p);
        let band = Band {
            field: &field,
            bounds: [[-0.83; 3], [0.83; 3]],
            levels: [0.2, 1.0],
        };
        let mut mesh = extract(&band, 12).unwrap();
        check(&mesh, &band);
        let faces = mesh.faces.clone();
        smooth(&mut mesh, &band, 4).unwrap();
        check(&mesh, &band);
        assert_eq!(faces, mesh.faces);
        improve(&mut mesh, &band, 4).unwrap();
        check(&mesh, &band);
        let before = mesh.points.clone();
        let faces = mesh.faces.clone();
        let mut masks = vec![0u8; mesh.points.len()];
        for (f, &l) in mesh.faces.iter().zip(&mesh.labels) {
            for &i in f {
                masks[i] |= 1 << l;
            }
        }
        assert!(redistribute_features(&mut mesh, &band, 10).unwrap() > 0);
        assert_eq!(faces, mesh.faces);
        for (i, &mask) in masks.iter().enumerate() {
            if mask.count_ones() != 2 {
                assert_eq!(before[i], mesh.points[i]);
            }
        }
        check(&mesh, &band);
        polish(&mut mesh, &band, 4).unwrap();
        check(&mesh, &band);
    }
    #[test]
    fn lattice_aligned_plane_band_has_shared_cap_vertices() {
        let field = |p: Point| p[0];
        let band = Band {
            field: &field,
            bounds: [[-1.; 3], [1.; 3]],
            levels: [-0.25, 0.25],
        };
        let mut mesh = extract(&band, 8).unwrap();
        check(&mesh, &band);
        smooth(&mut mesh, &band, 3).unwrap();
        check(&mesh, &band);
        improve(&mut mesh, &band, 4).unwrap();
        check(&mesh, &band);
    }
    #[test]
    fn invalid_input_returns_errors() {
        let field = |_: Point| f64::NAN;
        let band = Band {
            field: &field,
            bounds: [[-1.; 3], [1.; 3]],
            levels: [-0.25, 0.25],
        };
        assert!(extract(&band, 8).is_err());
        assert!(extract(&band, 0).is_err());
        let mut mesh = TriangleMesh {
            points: vec![[0.; 3]],
            faces: vec![[0, 1, 2]],
            labels: vec![0],
        };
        assert!(smooth(&mut mesh, &band, 1).is_err());
    }
}
