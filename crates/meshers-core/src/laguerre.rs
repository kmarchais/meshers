//! Conforming power-diagram cuts of a piecewise linear solid.
use crate::{MeshingError, Point, Tet, determinant, dot, lerp, sub};
use std::collections::{BTreeMap, HashMap};

mod improve;

type Face = [usize; 3];

/// A conforming Tet4 partition. Region IDs index the input sites.
#[derive(Clone, Debug)]
pub struct Partition {
    pub points: Vec<Point>,
    pub tetrahedra: Vec<Tet>,
    pub regions: Vec<u32>,
    pub surface: Vec<Face>,
    /// Index into the original boundary triangle array for each output triangle.
    pub surface_parents: Vec<usize>,
    sites: Vec<Point>,
    weights: Vec<f64>,
    eps: f64,
    periodic: [bool; 3],
    bounds: [Point; 2],
}

fn invalid(message: &str) -> MeshingError {
    MeshingError::InvalidOptions(message.into())
}

fn failed(message: &str) -> MeshingError {
    MeshingError::GenerationFailed(message.into())
}

// Each face loop is outward oriented. The mask records the smallest simplex
// of the parent tetrahedron containing a vertex, even at an exact tie.
#[derive(Clone, Copy)]
struct Vertex {
    point: Point,
    mask: u8,
}

struct Polyhedron {
    vertices: Vec<Vertex>,
    faces: Vec<Vec<usize>>,
}

impl Polyhedron {
    fn new(points: [Point; 4]) -> Self {
        Self {
            vertices: points
                .into_iter()
                .enumerate()
                .map(|(i, point)| Vertex {
                    point,
                    mask: 1 << i,
                })
                .collect(),
            faces: crate::tet_faces(&[0, 1, 2, 3])
                .map(|face| face.to_vec())
                .to_vec(),
        }
    }

    // Subtracting two powers gives an affine function, so interpolation
    // along a segment finds the exact cut of the linear solid.
    fn clip(&mut self, plane: &impl Fn(Point) -> f64, eps: f64) -> Result<bool, MeshingError> {
        let d: Vec<_> = self.vertices.iter().map(|v| plane(v.point)).collect();
        if !self.faces.iter().flatten().any(|&i| d[i] < -eps) {
            return Ok(false);
        }
        if !self.faces.iter().flatten().any(|&i| d[i] > eps) {
            return Ok(true);
        }
        let mut cuts = HashMap::new();
        let mut rim = BTreeMap::new();
        let mut clipped = Vec::new();
        for face in &self.faces {
            let mut loop_ids = Vec::new();
            for (a, b) in edges(face) {
                if d[a] <= eps {
                    loop_ids.push(a);
                }
                if (d[a] < -eps && d[b] > eps) || (d[b] < -eps && d[a] > eps) {
                    let i = *cuts.entry((a.min(b), a.max(b))).or_insert_with(|| {
                        let va = self.vertices[a];
                        let vb = self.vertices[b];
                        self.vertices.push(Vertex {
                            point: lerp(va.point, vb.point, d[a] / (d[a] - d[b])),
                            mask: va.mask | vb.mask,
                        });
                        self.vertices.len() - 1
                    });
                    loop_ids.push(i);
                }
            }
            if loop_ids.len() >= 3 {
                let on = |i: usize| i >= d.len() || d[i].abs() <= eps;
                for (a, b) in edges(&loop_ids) {
                    if on(a) && on(b) {
                        rim.insert(b, a);
                    }
                }
                clipped.push(loop_ids);
            }
        }
        let Some(&first) = rim.keys().next() else {
            return Err(failed("missing power cut polygon"));
        };
        let mut cap = vec![first];
        let mut current = first;
        while let Some(next) = rim.remove(&current) {
            current = next;
            if current == first {
                break;
            }
            cap.push(current);
        }
        if current != first || !rim.is_empty() || cap.len() < 3 {
            return Err(failed("inconsistent power cut polygon"));
        }
        clipped.push(cap);
        self.faces = clipped;
        Ok(true)
    }
}

fn edges(face: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
    face.iter()
        .copied()
        .zip(face.iter().copied().cycle().skip(1))
}

fn support(tet: Tet, mask: u8) -> Vec<usize> {
    let mut ids: Vec<_> = (0..4)
        .filter(|i| mask & (1 << i) != 0)
        .map(|i| tet[i])
        .collect();
    ids.sort_unstable();
    ids
}

type VertexKey = (Vec<usize>, Vec<usize>);

struct Cuts {
    nodes: HashMap<VertexKey, usize>,
    boundary: HashMap<Face, usize>,
    mesh: Partition,
}

impl Partition {
    fn power(&self, i: usize, p: Point) -> f64 {
        let v = sub(p, self.sites[i]);
        dot(v, v) - self.weights[i]
    }
}

impl Cuts {
    fn emit(
        &mut self,
        tet: Tet,
        owner: usize,
        candidates: &[usize],
        poly: Polyhedron,
    ) -> Result<(), MeshingError> {
        let mut ids = vec![usize::MAX; poly.vertices.len()];
        for &i in poly.faces.iter().flatten() {
            if ids[i] != usize::MAX {
                continue;
            }
            let v = poly.vertices[i];
            let simplex = support(tet, v.mask);
            ids[i] = if simplex.len() == 1 {
                simplex[0]
            } else {
                // Both adjacent tets and all incident grains must name a
                // junction identically, irrespective of clipping order.
                let level = self.mesh.power(owner, v.point);
                let tied: Vec<_> = candidates
                    .iter()
                    .copied()
                    .filter(|&j| (self.mesh.power(j, v.point) - level).abs() <= self.mesh.eps * 4.)
                    .collect();
                if tied.len() < simplex.len() {
                    return Err(failed("ambiguous power vertex"));
                }
                *self.nodes.entry((simplex, tied)).or_insert_with(|| {
                    self.mesh.points.push(v.point);
                    self.mesh.points.len() - 1
                })
            };
        }
        // Pulling triangulation restricts to the same fan on every common
        // polygon, even when its two loops have opposite orientations.
        // A linear projection orders translated cap polygons identically.
        // Fall back to the original insertion order for ordinary cuts.
        let rank = |i: usize| {
            if self.mesh.periodic.contains(&true) {
                dot(self.mesh.points[i], [1., 2_f64.sqrt(), 3_f64.sqrt()])
            } else {
                i as f64
            }
        };
        let compare = |a: usize, b: usize| rank(a).total_cmp(&rank(b)).then(a.cmp(&b));
        let apex = ids
            .iter()
            .copied()
            .filter(|&i| i != usize::MAX)
            .min_by(|&a, &b| compare(a, b))
            .unwrap();
        for face in poly.faces {
            let mask = face.iter().fold(0, |m, &i| m | poly.vertices[i].mask);
            let parent = if mask.count_ones() == 3 {
                let key: Face = support(tet, mask).try_into().unwrap();
                self.boundary.get(&key).copied()
            } else {
                None
            };
            let mut ring: Vec<_> = face.iter().map(|&i| ids[i]).collect();
            let start = ring
                .iter()
                .enumerate()
                .min_by(|a, b| compare(*a.1, *b.1))
                .unwrap()
                .0;
            ring.rotate_left(start);
            for edge in ring[1..].windows(2) {
                let tri = [ring[0], edge[0], edge[1]];
                if let Some(parent) = parent {
                    self.mesh.surface.push(tri);
                    self.mesh.surface_parents.push(parent);
                }
                if ring[0] != apex {
                    let cell = [apex, tri[0], tri[1], tri[2]];
                    self.mesh.tetrahedra.push(cell);
                    self.mesh.regions.push(owner as u32);
                }
            }
        }
        Ok(())
    }

    fn cut(&mut self, tet: Tet) -> Result<(), MeshingError> {
        let points = tet.map(|i| self.mesh.points[i]);
        let volume6 = determinant(points);
        if !volume6.is_finite() || volume6 <= 0. {
            return Err(invalid("expected positively oriented Tet4 cells"));
        }
        let scores: Vec<_> = (0..self.mesh.sites.len())
            .map(|i| points.map(|p| self.mesh.power(i, p)))
            .collect();
        let winners: [usize; 4] = std::array::from_fn(|k| {
            (0..scores.len())
                .min_by(|&a, &b| scores[a][k].total_cmp(&scores[b][k]))
                .unwrap()
        });
        // A site beaten by one competitor at all four corners cannot
        // contribute. A site with no winning corner may still cut the tet.
        let candidates: Vec<_> = (0..scores.len())
            .filter(|&i| {
                !winners
                    .iter()
                    .any(|&j| (0..4).all(|k| scores[j][k] + self.mesh.eps * 4. < scores[i][k]))
            })
            .collect();
        let start = self.mesh.tetrahedra.len();
        'grain: for &i in &candidates {
            let mut poly = Polyhedron::new(points);
            for &j in &candidates {
                if i != j
                    && !poly.clip(
                        &|p| self.mesh.power(i, p) - self.mesh.power(j, p),
                        self.mesh.eps,
                    )?
                {
                    continue 'grain;
                }
            }
            self.emit(tet, i, &candidates, poly)?;
        }
        let mut sum = 0.;
        for cell in &self.mesh.tetrahedra[start..] {
            let v = determinant(cell.map(|i| self.mesh.points[i]));
            if !v.is_finite() || v <= 0. {
                return Err(failed("degenerate Laguerre tetrahedron"));
            }
            sum += v;
        }
        if (sum - volume6).abs() > 1e-8 * volume6 {
            return Err(failed("power partition did not conserve parent volume"));
        }
        Ok(())
    }
}

/// Partition a positive, conforming Tet4 mesh by minimum squared distance
/// minus weight. Supply squared radii for a Laguerre diagram or zero weights
/// for Voronoi. Sites may have empty cells. The exterior skin must be complete.
pub fn partition(
    points: &[Point],
    tetrahedra: &[Tet],
    surface: &[Face],
    sites: &[Point],
    weights: &[f64],
) -> Result<Partition, MeshingError> {
    partition_images(points, tetrahedra, surface, sites, weights, [false; 3])
}

/// Cut with explicitly replicated sites. Regions index the replicated list.
/// Selected axes span the mesh bounding box and must have matching caps.
pub fn partition_images(
    points: &[Point],
    tetrahedra: &[Tet],
    surface: &[Face],
    sites: &[Point],
    weights: &[f64],
    periodic: [bool; 3],
) -> Result<Partition, MeshingError> {
    if sites.is_empty()
        || sites.len() >= u32::MAX as usize
        || sites.len() != weights.len()
        || tetrahedra.is_empty()
        || tetrahedra.iter().flatten().any(|&i| i >= points.len())
        || points
            .iter()
            .chain(sites)
            .flatten()
            .chain(weights)
            .any(|x| !x.is_finite())
    {
        return Err(invalid(
            "expected finite points, valid Tet4 connectivity and one weight per site",
        ));
    }
    // Scale power ties to the solid. A distant empty site must not widen
    // the tolerance between two nearby grains.
    let origin = points[tetrahedra[0][0]];
    let distance2 = |p| {
        let v = sub(p, origin);
        dot(v, v)
    };
    let scale = tetrahedra
        .iter()
        .flatten()
        .map(|&i| distance2(points[i]))
        .fold(0., f64::max);
    let weights: Vec<_> = weights.iter().map(|w| w - weights[0]).collect();
    if !scale.is_finite()
        || scale == 0.
        || sites.iter().any(|&p| !distance2(p).is_finite())
        || weights.iter().any(|w| !w.is_finite())
    {
        return Err(invalid("unrepresentable power scale"));
    }
    for (i, p) in sites.iter().enumerate() {
        if sites[..i].contains(p) {
            return Err(invalid("site centers must be distinct"));
        }
    }
    let boundary: HashMap<_, _> = surface
        .iter()
        .enumerate()
        .map(|(i, &f)| (crate::face_key(f), i))
        .collect();
    if boundary.len() != surface.len()
        || skin(&crate::boundary(tetrahedra).map_err(MeshingError::InvalidOptions)?)
            != skin(surface)
    {
        return Err(invalid("expected the complete exterior surface"));
    }
    let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for &i in tetrahedra.iter().flatten() {
        for k in 0..3 {
            bounds[0][k] = bounds[0][k].min(points[i][k]);
            bounds[1][k] = bounds[1][k].max(points[i][k]);
        }
    }
    if periodic.contains(&true) {
        // Image expansion and cap matching must use the same domain.
        // Unused points can enlarge the box or create spurious seam pairs.
        let mut used = vec![false; points.len()];
        for &i in tetrahedra.iter().flatten() {
            used[i] = true;
        }
        if used.contains(&false) {
            return Err(invalid(
                "periodic partitions require all points to belong to tetrahedra",
            ));
        }
        crate::implicit::periodic_pairs(points, surface, bounds, periodic)
            .map_err(MeshingError::InvalidOptions)?;
    }
    let mut cuts = Cuts {
        nodes: HashMap::new(),
        boundary,
        mesh: Partition {
            points: points.to_vec(),
            tetrahedra: Vec::new(),
            regions: Vec::new(),
            surface: Vec::new(),
            surface_parents: Vec::new(),
            sites: sites.to_vec(),
            weights,
            periodic,
            bounds,
            eps: scale * 128. * f64::EPSILON,
        },
    };
    for &tet in tetrahedra {
        cuts.cut(tet)?;
    }
    cuts.mesh.check()?;
    Ok(cuts.mesh)
}

impl Partition {
    /// Validate the final cap triangulation and return low-to-high node IDs.
    pub fn periodic_pairs(&self) -> Result<[Vec<[usize; 2]>; 3], MeshingError> {
        crate::implicit::periodic_pairs(&self.points, &self.surface, self.bounds, self.periodic)
            .map_err(MeshingError::GenerationFailed)
    }

    fn check(&self) -> Result<(), MeshingError> {
        // Power differences are affine. Testing the four vertices certifies
        // containment throughout a linear element, including after relocation.
        let minima: Vec<_> = self
            .points
            .iter()
            .map(|&p| {
                (0..self.sites.len())
                    .map(|i| self.power(i, p))
                    .fold(f64::INFINITY, f64::min)
            })
            .collect();
        for (t, &owner) in self.tetrahedra.iter().zip(&self.regions) {
            let volume6 = determinant(t.map(|i| self.points[i]));
            if !volume6.is_finite() || volume6 <= 0. {
                return Err(failed("nonpositive or nonfinite partition volume"));
            }
            if t.iter()
                .any(|&i| self.power(owner as usize, self.points[i]) > minima[i] + 4. * self.eps)
            {
                return Err(failed("tetrahedron crosses a power interface"));
            }
        }
        let exterior = crate::boundary(&self.tetrahedra).map_err(MeshingError::GenerationFailed)?;
        if skin(&exterior) != skin(&self.surface) {
            return Err(failed("unmatched face in power partition"));
        }
        Ok(())
    }
}

fn skin(faces: &[Face]) -> Vec<Face> {
    let mut keys: Vec<_> = faces.iter().copied().map(crate::face_key).collect();
    keys.sort_unstable();
    keys
}
