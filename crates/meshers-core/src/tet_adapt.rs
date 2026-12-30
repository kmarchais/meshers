//! Size-driven tetrahedral adaptation with exact implicit boundary projection.
//!
//! The operations follow MMG's local remeshing loop (split long edges, collapse short
//! ones, swap for quality, relocate vertices), but boundary vertices are projected onto
//! the implicit field instead of a reconstructed surface. Boundary sizes come from the
//! chord sag of the exact surface: a triangle of side `l` whose vertex normals differ by
//! `theta` sags by about `l * theta / 6`. Interior sizes grade away from the boundary.
//!
//! Periodic axes are adapted on the torus: copies of a vertex on opposite box faces are
//! merged, geometry uses minimal-image displacements, and the periodic box planes become
//! internal constrained faces. Unfolding the result recreates identical opposite faces.
use crate::{Mesh, Point, cross, determinant, dot, geometry::Geometry, norm, quality, sub};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

#[derive(Default)]
struct FxHasher(u64);

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0.rotate_left(5) ^ u64::from(b)).wrapping_mul(0x517cc1b727220a95);
        }
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.0 = (self.0.rotate_left(5) ^ (i as u64)).wrapping_mul(0x517cc1b727220a95);
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.0 = (self.0.rotate_left(5) ^ i).wrapping_mul(0x517cc1b727220a95);
    }
    #[inline]
    fn write_i64(&mut self, i: i64) {
        self.write_u64(i as u64);
    }
    #[inline]
    fn write_u8(&mut self, i: u8) {
        self.0 = (self.0.rotate_left(5) ^ u64::from(i)).wrapping_mul(0x517cc1b727220a95);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

/// Stack-backed buffer for small transient collections, falling back to the heap only on overflow.
struct InlineBuf<T: Copy, const N: usize> {
    inline: [T; N],
    len: usize,
    heap: Vec<T>,
}

impl<T: Copy, const N: usize> InlineBuf<T, N> {
    #[inline]
    fn new(default: T) -> Self {
        Self {
            inline: [default; N],
            len: 0,
            heap: Vec::new(),
        }
    }

    #[inline]
    fn push(&mut self, value: T) {
        if self.heap.is_empty() {
            if self.len < N {
                self.inline[self.len] = value;
                self.len += 1;
            } else {
                self.heap.reserve(N * 2);
                self.heap.extend_from_slice(&self.inline);
                self.heap.push(value);
            }
        } else {
            self.heap.push(value);
        }
    }

    #[inline]
    fn as_slice(&self) -> &[T] {
        if self.heap.is_empty() {
            &self.inline[..self.len]
        } else {
            &self.heap
        }
    }

    #[inline]
    fn len(&self) -> usize {
        if self.heap.is_empty() {
            self.len
        } else {
            self.heap.len()
        }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Maximum sampled distance between boundary triangles and the implicit walls.
    pub tolerance: f64,
    pub min_length: f64,
    pub max_length: f64,
    /// Maximum growth of the target length per unit distance (MMG's hgrad - 1).
    pub gradation: f64,
    /// Sheet bands: at least this many element lengths across the local thickness.
    /// Zero disables the thickness limit.
    pub layers: f64,
    pub iterations: usize,
    /// Smallest MMG quality an operation may create, unless the worst affected
    /// element was already worse.
    pub quality_guard: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            tolerance: 0.01,
            min_length: 1e-3,
            max_length: 0.25,
            gradation: 0.3,
            layers: 0.,
            iterations: 4,
            quality_guard: 0.3,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub splits: usize,
    pub collapses: usize,
    pub swaps: usize,
    pub moves: usize,
    pub error_splits: usize,
    pub maximum_error: f64,
    /// Wall-clock seconds per phase: sizing, split, collapse, edge removal,
    /// face swap, relocation, error enforcement and unfolding.
    pub seconds: [f64; 7],
}

const SPLIT: f64 = 4. / 3.;
const COLLAPSE: f64 = 4. / 5.;
const SIZING_SAFETY: f64 = 0.8;
const WALL: u8 = 1;

type Face = [usize; 3];
type FillTet = ([usize; 4], f64, f64);
type EdgeSampleKey = ([usize; 2], u8);

/// Bisection preserves the orientation of either a face or a volume cell.
pub(crate) fn bisect<const N: usize>(
    t: [usize; N],
    [a, b]: [usize; 2],
    mid: usize,
) -> [[usize; N]; 2] {
    [
        t.map(|v| if v == a { mid } else { v }),
        t.map(|v| if v == b { mid } else { v }),
    ]
}

/// Total order for finite sizes in a heap.
#[derive(Clone, Copy)]
struct Ordered(f64);
impl PartialEq for Ordered {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for Ordered {}
impl PartialOrd for Ordered {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Ordered {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.0.total_cmp(&other.0)
    }
}

fn sorted(mut f: Face) -> Face {
    f.sort_unstable();
    f
}

fn unit(a: Point) -> Point {
    let n = norm(a);
    if n > 0. { a.map(|v| v / n) } else { a }
}

fn angle(a: Point, b: Point) -> f64 {
    norm(cross(a, b)).atan2(dot(a, b))
}

/// MMG-normalized quality: 1 for the regular tetrahedron, 0 when flat or inverted.
#[inline]
fn mmg(p: [Point; 4]) -> f64 {
    let e01 = sub(p[1], p[0]);
    let e02 = sub(p[2], p[0]);
    let e03 = sub(p[3], p[0]);
    let det = dot(e01, cross(e02, e03));
    if det <= 0. {
        return 0.;
    }
    let e12 = sub(p[2], p[1]);
    let e13 = sub(p[3], p[1]);
    let e23 = sub(p[3], p[2]);
    let s = dot(e01, e01)
        + dot(e02, e02)
        + dot(e03, e03)
        + dot(e12, e12)
        + dot(e13, e13)
        + dot(e23, e23);
    mmg_from_pos_det_s(p, det, s)
}

#[inline]
fn mmg_from_pos_det_s(p: [Point; 4], det: f64, s: f64) -> f64 {
    if s > 1e-150 && s < 1e150 {
        let val = (12.0 * 3.0_f64.sqrt()) * det / (s * s.sqrt());
        if val.is_finite() {
            return val;
        }
    }
    quality(p).powf(1.5)
}

/// Returns `(mmg_of_positively_oriented, signed_det)` in a single pass.
#[inline]
fn mmg_abs_with_det(p: [Point; 4]) -> (f64, f64) {
    let e01 = sub(p[1], p[0]);
    let e02 = sub(p[2], p[0]);
    let e03 = sub(p[3], p[0]);
    let det = dot(e01, cross(e02, e03));
    let abs_det = det.abs();
    if abs_det == 0. || !abs_det.is_finite() {
        return (0., det);
    }
    let e12 = sub(p[2], p[1]);
    let e13 = sub(p[3], p[1]);
    let e23 = sub(p[3], p[2]);
    let s = dot(e01, e01)
        + dot(e02, e02)
        + dot(e03, e03)
        + dot(e12, e12)
        + dot(e13, e13)
        + dot(e23, e23);
    (mmg_from_pos_det_s(p, abs_det, s), det)
}

/// Fast threshold check for `mmg(p) >= floor` (`!strict_gt`) or `mmg(p) > floor && mmg(p) > 0.`
/// (`strict_gt`), avoiding `sqrt` and division outside a narrow band around `floor`.
/// On pass returns `Some((det, s))` where `s == 0.0` indicates `det` already stores exact `mmg`.
#[inline]
fn mmg_check_threshold(
    p: [Point; 4],
    floor: f64,
    floor_sq: f64,
    strict_gt: bool,
) -> Option<(f64, f64)> {
    let e01 = sub(p[1], p[0]);
    let e02 = sub(p[2], p[0]);
    let e03 = sub(p[3], p[0]);
    let det = dot(e01, cross(e02, e03));
    if det <= 0. {
        return (!strict_gt && 0. >= floor).then_some((0., 0.));
    }
    let e12 = sub(p[2], p[1]);
    let e13 = sub(p[3], p[1]);
    let e23 = sub(p[3], p[2]);
    let s = dot(e01, e01)
        + dot(e02, e02)
        + dot(e03, e03)
        + dot(e12, e12)
        + dot(e13, e13)
        + dot(e23, e23);
    if s > 1e-95 && s < 1e95 && floor >= 0. {
        let lhs = 432.0 * det * det;
        let rhs = floor_sq * (s * s * s);
        if rhs > 1e-280 || floor == 0. {
            if lhs < rhs * (1.0 - 1e-12) {
                return None;
            }
            if lhs > rhs * (1.0 + 1e-12) {
                return Some((det, s));
            }
        }
    }
    let q = mmg_from_pos_det_s(p, det, s);
    let ok = if strict_gt {
        q > floor && q > 0.
    } else {
        q >= floor
    };
    if ok {
        if s > 1e-150 && s < 1e150 {
            Some((det, s))
        } else {
            Some((q, 0.0))
        }
    } else {
        None
    }
}

#[inline]
fn mmg_from_cached_ds((det, s): (f64, f64)) -> f64 {
    if s != 0.0 {
        (12.0 * 3.0_f64.sqrt()) * det / (s * s.sqrt())
    } else {
        det
    }
}

struct Tets<'g, G: Geometry> {
    g: &'g G,
    bounds: [Point; 2],
    threshold: f64,
    points: Vec<Point>,
    /// Bit 0: implicit wall. Bits 2 + 2a + side: box plane.
    masks: Vec<u8>,
    features: Vec<u64>,
    /// Outward wall normal for wall vertices, zero otherwise.
    normals: Vec<Point>,
    frozen: Vec<bool>,
    tets: Vec<[usize; 4]>,
    alive: Vec<bool>,
    /// Cached MMG quality per tetrahedron, synchronized on creation and local modification.
    tet_mmg: Vec<f64>,
    live_tetrahedra: usize,
    vt: Vec<Vec<usize>>,
    /// Boundary faces (sorted) and their label: 0 wall, 2.. box plane.
    faces: FastMap<Face, u8>,
    constraint_faces: Option<FastMap<Face, u64>>,
    /// Incident boundary faces per vertex paired with their cached face label.
    vb: Vec<Vec<(Face, u8)>>,
    /// Box length along periodic axes.
    period: [Option<f64>; 3],
    any_periodic: bool,
    /// Generation-stamped vertex scratch array for O(deg) deduplication and link tests.
    stamp: Vec<u32>,
    stamp_gen: u32,
    /// Reusable scratch buffers to avoid per-attempt stack zeroing or heap allocation.
    trial_mmg: Vec<(f64, f64)>,
    shell_scratch: Vec<usize>,
    /// Wall vertices inserted short of the surface, still to be projected.
    pending: Vec<usize>,
    /// Let two crossings of the wall with one box edge merge along that edge.
    merge_corners: bool,
}

impl<'g, G: Geometry> Tets<'g, G> {
    fn new(mesh: &Mesh, g: &'g G, threshold: f64, periodic: [bool; 3]) -> Self {
        Self::with_constraints(mesh, g, threshold, periodic, None)
    }

    fn with_constraints(
        mesh: &Mesh,
        g: &'g G,
        threshold: f64,
        periodic: [bool; 3],
        constraints: Option<&[crate::implicit::intersection::ConstraintMask]>,
    ) -> Self {
        let bounds = g.bounds();
        let [lo, hi] = bounds;
        let period = std::array::from_fn(|a| periodic[a].then(|| hi[a] - lo[a]));
        let any_periodic = periodic.iter().any(|&axis| axis);
        // Coordinate buckets identify periodic copies, not distinct vertices of a
        // nonperiodic seed. Even an ulp-wide valid cell must retain its topology.
        let (points, map): (Vec<Point>, Vec<usize>) = if any_periodic {
            let mut index: FastMap<[i64; 3], usize> =
                FastMap::with_capacity_and_hasher(mesh.points.len(), Default::default());
            let mut points = Vec::with_capacity(mesh.points.len());
            let map: Vec<usize> = mesh
                .points
                .iter()
                .map(|&p| {
                    let c: Point = std::array::from_fn(|a| {
                        if periodic[a] && p[a] == hi[a] {
                            lo[a]
                        } else {
                            p[a]
                        }
                    });
                    let key: [i64; 3] = std::array::from_fn(|a| {
                        ((c[a] - lo[a]) / (hi[a] - lo[a]) * 1e11).round() as i64
                    });
                    *index.entry(key).or_insert_with(|| {
                        points.push(c);
                        points.len() - 1
                    })
                })
                .collect();
            (points, map)
        } else {
            (mesh.points.clone(), (0..mesh.points.len()).collect())
        };
        let n = points.len();
        let tets: Vec<[usize; 4]> = mesh.tets.iter().map(|t| t.map(|i| map[i])).collect();
        let mut s = Self {
            g,
            bounds,
            threshold,
            points,
            masks: vec![0; n],
            features: if let Some(masks) = constraints {
                masks.iter().map(|&mask| u64::from(mask)).collect()
            } else if g.halfspaces().is_some() {
                vec![0; n]
            } else {
                Vec::new()
            },
            normals: vec![[0.; 3]; n],
            frozen: vec![false; n],
            alive: vec![true; tets.len()],
            tet_mmg: Vec::with_capacity(tets.len()),
            live_tetrahedra: tets.len(),
            tets,
            vt: vec![Vec::new(); n],
            faces: FastMap::default(),
            constraint_faces: constraints.map(|_| FastMap::default()),
            vb: vec![Vec::new(); n],
            period,
            any_periodic,
            stamp: vec![0; n],
            stamp_gen: 0,
            trial_mmg: Vec::with_capacity(64),
            shell_scratch: Vec::with_capacity(16),
            pending: Vec::new(),
            merge_corners: false,
        };
        for (t, tet) in s.tets.iter().enumerate() {
            for &v in tet {
                s.vt[v].push(t);
            }
        }
        s.tet_mmg = s
            .tets
            .iter()
            .map(|&tet| mmg(s.tet_points(tet, None)))
            .collect();
        for &f in &mesh.surface {
            let p = f.map(|i| mesh.points[i]);
            let mut label = 0;
            for a in 0..3 {
                if p.iter().all(|q| q[a] == lo[a]) {
                    label = 2 + 2 * a as u8;
                } else if p.iter().all(|q| q[a] == hi[a]) {
                    // Opposite periodic faces are one internal plane on the torus.
                    label = if periodic[a] { 2 } else { 3 } + 2 * a as u8;
                }
            }
            let f = f.map(|i| map[i]);
            if !s.faces.contains_key(&sorted(f)) {
                let features = f.iter().fold(u64::MAX, |mask, &v| mask & s.feature_mask(v));
                s.add_feature_face(f, label, features);
            }
        }
        for v in 0..n {
            s.refresh(v);
        }
        // A preceding adaptation may have inserted a partially projected wall
        // vertex. Rebuilding after optimization must recover that work from the
        // geometry: the mesh itself does not carry the pending queue.
        let projection_precision = (0..3).map(|a| hi[a] - lo[a]).fold(0., f64::max) * 1e-10;
        s.pending = (0..n)
            .filter(|&v| {
                if s.masks[v] & WALL == 0 {
                    return false;
                }
                if constraints.is_some() {
                    return true;
                }
                if g.halfspaces().is_some() {
                    return false;
                }
                let locked = std::array::from_fn(|a| (s.masks[v] >> (2 + 2 * a)) & 3 != 0);
                s.distance(s.points[v], locked) > projection_precision
            })
            .collect();
        s
    }

    #[inline]
    fn next_stamp(&mut self) -> u32 {
        if self.stamp_gen == u32::MAX {
            self.stamp.fill(0);
            self.stamp_gen = 1;
        } else {
            self.stamp_gen += 1;
        }
        self.stamp_gen
    }

    #[inline]
    fn next_stamp_pair(&mut self) -> (u32, u32) {
        if self.stamp_gen >= u32::MAX - 1 {
            self.stamp.fill(0);
            self.stamp_gen = 2;
            (1, 2)
        } else {
            let a = self.stamp_gen + 1;
            let b = a + 1;
            self.stamp_gen = b;
            (a, b)
        }
    }

    /// Whether moving `v` to `q` keeps every incident tetrahedron inside one
    /// periodic cell. The torus mesh stays valid when a tetrahedron straddles a
    /// periodic plane, but unfolding needs that plane resolved by faces.
    fn keeps_cells(&self, v: usize, q: Point) -> bool {
        if !self.any_periodic {
            return true;
        }
        self.vt[v].iter().all(|&t| {
            let tet = self.tets[t];
            let (p, moved_idx) = self.tet_points_moved(tet, v, q);
            self.in_one_cell_local(p, Some(moved_idx), tet, v)
        })
    }

    fn in_one_cell(&self, moved: [Option<Point>; 4], tet: [usize; 4], v: usize) -> bool {
        if !self.any_periodic {
            return true;
        }
        let raw: [Point; 4] = std::array::from_fn(|k| moved[k].unwrap_or(self.points[tet[k]]));
        let moved_idx = (0..4).find(|&k| moved[k].is_some());
        self.in_one_cell_local(self.local(raw), moved_idx, tet, v)
    }

    #[inline]
    fn in_one_cell_local(
        &self,
        p: [Point; 4],
        moved_idx: Option<usize>,
        tet: [usize; 4],
        v: usize,
    ) -> bool {
        if !self.any_periodic {
            return true;
        }
        let [lo, hi] = self.bounds;
        for a in 0..3 {
            let Some(l) = self.period[a] else { continue };
            let c = (p[0][a] + p[1][a] + p[2][a] + p[3][a]) * 0.25;
            let shift = if c >= lo[a] && c < hi[a] - 1e-12 * l {
                0.0
            } else {
                ((c - lo[a]) / l).floor() * l
            };
            let eps = 1e-9 * l;
            let lo_eps = lo[a] - eps;
            let hi_eps = hi[a] + eps;
            let strict_mask = v != usize::MAX && (self.masks[v] >> (2 + 2 * a)) & 3 == 0;
            for k in 0..4 {
                let x = p[k][a] - shift;
                if strict_mask && moved_idx == Some(k) && tet[k] == v {
                    if !(x > lo[a] && x < hi[a]) {
                        return false;
                    }
                } else if !(x >= lo_eps && x <= hi_eps) {
                    return false;
                }
            }
        }
        true
    }

    /// Minimal-image displacement from `a` to `b`.
    #[inline]
    fn delta(&self, a: Point, b: Point) -> Point {
        if !self.any_periodic {
            return [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        }
        std::array::from_fn(|k| self.delta_axis(k, a[k], b[k]))
    }

    #[inline]
    fn delta_axis(&self, a: usize, from: f64, to: f64) -> f64 {
        let d = to - from;
        if let Some(l) = self.period[a] {
            if d.abs() < 0.5 * l {
                d
            } else {
                d - l * (d / l).round()
            }
        } else {
            d
        }
    }

    /// Bring a point into the box along periodic axes.
    fn wrap(&self, mut p: Point) -> Point {
        if !self.any_periodic {
            return p;
        }
        let [lo, _] = self.bounds;
        for a in 0..3 {
            if let Some(l) = self.period[a] {
                p[a] = lo[a] + (p[a] - lo[a]).rem_euclid(l);
            }
        }
        p
    }

    /// Unwrapped coordinates of a simplex, relative to its first vertex.
    #[inline]
    fn local<const N: usize>(&self, mut raw: [Point; N]) -> [Point; N] {
        if !self.any_periodic || N <= 1 {
            return raw;
        }
        let base = raw[0];
        for a in 0..3 {
            if let Some(l) = self.period[a] {
                let half = 0.5 * l;
                let b0 = base[a];
                for p in &mut raw[1..] {
                    let d = p[a] - b0;
                    if d.abs() >= half {
                        p[a] = b0 + (d - l * (d / l).round());
                    }
                }
            }
        }
        raw
    }

    fn add_feature_face(&mut self, f: Face, label: u8, features: u64) {
        let key = sorted(f);
        if let Some(faces) = &mut self.constraint_faces {
            faces.insert(key, features);
        }
        self.faces.insert(key, label);
        for v in key {
            self.vb[v].push((key, label));
            self.masks[v] |= if label == 0 { WALL } else { 1 << label };
        }
    }

    fn remove_face(&mut self, key: Face) -> Option<u8> {
        let label = self.faces.remove(&key)?;
        if let Some(faces) = &mut self.constraint_faces {
            faces.remove(&key);
        }
        for v in key {
            self.vb[v].retain(|&(f, _)| f != key);
        }
        Some(label)
    }

    /// Recompute a vertex's constraint mask, normal and frozen state.
    fn refresh(&mut self, v: usize) {
        self.refresh_inner(v, true, None);
    }

    /// Recompute topology-derived mask/features/frozen state for an unmoved vertex,
    /// reusing its cached wall normal when it was already on the wall.
    fn refresh_topology(&mut self, v: usize) {
        self.refresh_inner(v, false, None);
    }

    fn refresh_inner(&mut self, v: usize, moved: bool, known_normal: Option<Point>) {
        let old_mask = self.masks[v];
        let mut mask = 0;
        for &(_, label) in &self.vb[v] {
            mask |= if label == 0 { WALL } else { 1 << label };
        }
        self.masks[v] = mask;
        if let Some(faces) = &self.constraint_faces {
            self.features[v] = self.vb[v].iter().fold(0, |mask, (f, _)| mask | faces[f]);
        }
        if let Some(planes) = self.g.halfspaces() {
            let tolerance = self.feature_tolerance();
            self.features[v] = if self.g.halfspace_regions().is_some() {
                self.vb[v]
                    .iter()
                    .filter(|&&(_, label)| label == 0)
                    .fold(0, |mask, (face, _)| {
                        mask | face.iter().fold(u64::MAX, |common, &w| {
                            common & crate::polyhedral::active(planes, self.points[w], tolerance)
                        })
                    })
            } else {
                crate::polyhedral::active(planes, self.points[v], tolerance)
            };
        }
        if mask & WALL != 0 {
            if let Some(n) = known_normal {
                self.normals[v] = n;
            } else if moved || old_mask & WALL == 0 || self.normals[v] == [0.; 3] {
                self.normals[v] = self.outward(self.points[v]);
            }
        } else {
            self.normals[v] = [0.; 3];
        }
        // Points fixed by three constraints (box corners, a wall crossing a box edge)
        // never move; curves and box edges slide along their line.
        self.frozen[v] = if let Some(planes) = self.g.halfspaces()
            && self.feature_mask(v) != 0
        {
            let locked = std::array::from_fn(|a| (mask >> (2 + 2 * a)) & 3 != 0);
            crate::polyhedral::constraint_rank(planes, self.feature_mask(v), locked) == 3
        } else if let Some(fields) = self.g.constraints() {
            let features = self.feature_mask(v);
            let locked = std::array::from_fn(|a| (mask >> (2 + 2 * a)) & 3 != 0);
            if features.count_ones() >= 3 {
                // Keep nonlinear corners fixed, including singular junctions.
                true
            } else if features.count_ones() as usize + locked.iter().filter(|&&x| x).count() < 3 {
                false
            } else {
                let planes: Vec<[f64; 4]> = fields
                    .iter()
                    .enumerate()
                    .map(|(j, field)| {
                        if features & (1u64 << j) == 0 {
                            return [0.; 4];
                        }
                        let n = unit(self.constraint_gradient(*field, self.points[v]));
                        [n[0], n[1], n[2], 0.]
                    })
                    .collect();
                crate::polyhedral::constraint_rank(&planes, features, locked) == 3
            }
        } else {
            mask.count_ones() >= 3 || self.feature_mask(v).count_ones() >= 2
        };
    }

    fn feature_mask(&self, v: usize) -> u64 {
        self.features.get(v).copied().unwrap_or(0)
    }

    fn feature_tolerance(&self) -> f64 {
        let [lo, hi] = self.bounds;
        (0..3).map(|a| hi[a] - lo[a]).fold(0., f64::max) * 1e-11
    }

    fn outward(&self, p: Point) -> Point {
        if self.g.band() {
            let (v, g) = self.g.value_and_gradient(p);
            let sign = if v < 0. { -1. } else { 1. };
            unit(g.map(|x| sign * x))
        } else {
            unit(self.g.gradient(p))
        }
    }

    fn level(&self, p: Point) -> f64 {
        if self.g.band() {
            self.g.level(self.g.value(p), self.threshold)
        } else {
            0.
        }
    }

    /// Newton projection onto the wall through `p`, holding box coordinates in `mask`.
    fn project(&self, mut p: Point, mask: u8, level: f64, features: u64) -> Option<Point> {
        let [lo, hi] = self.bounds;
        let locked: [bool; 3] = std::array::from_fn(|a| (mask >> (2 + 2 * a)) & 3 != 0);
        for a in 0..3 {
            if mask & (1 << (2 + 2 * a)) != 0 {
                p[a] = lo[a];
            }
            if mask & (1 << (3 + 2 * a)) != 0 {
                p[a] = hi[a];
            }
        }
        if let Some(fields) = self.g.constraints() {
            let p = crate::projection::onto_constraints(fields, features, p, locked, self.bounds)?;
            return (self.g.contains(p)
                && fields.iter().all(|field| {
                    let residual = field.value(p);
                    residual <= 0.
                        || residual
                            <= crate::norm(self.constraint_gradient(*field, p))
                                * self.feature_tolerance()
                }))
            .then_some(p);
        }
        if let Some(planes) = self.g.halfspaces() {
            let p = crate::polyhedral::project(
                planes,
                p,
                features,
                locked,
                self.feature_tolerance(),
                self.g.halfspace_regions(),
            )?;
            return self.g.contains(p).then_some(p);
        }
        if mask & WALL == 0 {
            return self.g.contains(p).then_some(p);
        }
        let scale = (0..3).map(|a| hi[a] - lo[a]).fold(0., f64::max);
        let q = crate::projection::onto_level(self.g, p, level, locked, 0.05 * scale)?;
        if self.g.contains(q) {
            return Some(q);
        }
        // Unconstrained Newton projection near a grazing box cap can step
        // outside the domain; hold any violated axis at `p` so the projected
        // vertex stays strictly inside the box on the exact level set.
        let mut held = locked;
        for a in 0..3 {
            if q[a] < lo[a] || q[a] > hi[a] {
                held[a] = true;
            }
        }
        if held != locked && held.iter().any(|&l| !l) {
            let q2 = crate::projection::onto_level(self.g, p, level, held, 0.05 * scale)?;
            if self.g.contains(q2) {
                return Some(q2);
            }
        }
        None
    }

    #[inline]
    fn tet_points(&self, t: [usize; 4], moved: Option<(usize, Point)>) -> [Point; 4] {
        self.local(t.map(|i| match moved {
            Some((j, q)) if i == j => q,
            _ => self.points[i],
        }))
    }

    #[inline]
    fn tet_points_moved(&self, t: [usize; 4], moved_v: usize, q: Point) -> ([Point; 4], usize) {
        let mut raw = [[0.0; 3]; 4];
        let mut moved_idx = 4;
        for k in 0..4 {
            if t[k] == moved_v {
                raw[k] = q;
                moved_idx = k;
            } else {
                raw[k] = self.points[t[k]];
            }
        }
        (self.local(raw), moved_idx)
    }

    fn shell(&self, u: usize, v: usize) -> Vec<usize> {
        self.vt[u]
            .iter()
            .copied()
            .filter(|&t| self.tets[t].contains(&v))
            .collect()
    }

    #[inline]
    fn shell_inline(&self, u: usize, v: usize) -> InlineBuf<usize, 16> {
        let mut out = InlineBuf::new(0);
        for &t in &self.vt[u] {
            if self.tets[t].contains(&v) {
                out.push(t);
            }
        }
        out
    }

    #[inline]
    fn has_edge(&self, u: usize, v: usize) -> bool {
        let (small, other) = if self.vt[u].len() <= self.vt[v].len() {
            (&self.vt[u], v)
        } else {
            (&self.vt[v], u)
        };
        small.iter().any(|&t| self.tets[t].contains(&other))
    }

    #[inline]
    fn has_edge_face(&self, u: usize, v: usize) -> bool {
        self.masks[u] != 0 && self.masks[v] != 0 && self.vb[u].iter().any(|(f, _)| f.contains(&v))
    }

    fn adjacent(&self, u: usize) -> Vec<usize> {
        let mut out: Vec<usize> = self.vt[u]
            .iter()
            .flat_map(|&t| self.tets[t])
            .filter(|&w| w != u)
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    #[cfg(test)]
    fn edges(&self) -> Vec<[usize; 2]> {
        let mut out = Vec::with_capacity(self.live_tetrahedra * 2);
        let mut neighbors = Vec::with_capacity(32);
        for u in 0..self.points.len() {
            if self.vt[u].is_empty() {
                continue;
            }
            neighbors.clear();
            for &t in &self.vt[u] {
                for &w in &self.tets[t] {
                    if w > u {
                        neighbors.push(w);
                    }
                }
            }
            neighbors.sort_unstable();
            neighbors.dedup();
            for &w in &neighbors {
                out.push([u, w]);
            }
        }
        out
    }

    fn edges_with_lengths(&mut self) -> Vec<([usize; 2], f64)> {
        let mut out = Vec::with_capacity(self.live_tetrahedra * 2);
        for u in 0..self.points.len() {
            if self.vt[u].is_empty() {
                continue;
            }
            let s = self.next_stamp();
            let pu = self.points[u];
            for idx in 0..self.vt[u].len() {
                let tet = self.tets[self.vt[u][idx]];
                for w in tet {
                    if w > u && self.stamp[w] != s {
                        self.stamp[w] = s;
                        out.push(([u, w], norm(self.delta(pu, self.points[w]))));
                    }
                }
            }
        }
        out
    }

    #[inline]
    fn length(&self, u: usize, v: usize) -> f64 {
        norm(self.delta(self.points[u], self.points[v]))
    }

    #[inline]
    fn length_sq(&self, u: usize, v: usize) -> f64 {
        let d = self.delta(self.points[u], self.points[v]);
        dot(d, d)
    }

    /// Boundary faces containing edge `uv`.
    fn edge_faces(&self, u: usize, v: usize) -> Vec<Face> {
        self.vb[u]
            .iter()
            .filter_map(|&(f, _)| f.contains(&v).then_some(f))
            .collect()
    }

    #[inline]
    fn edge_faces_inline(&self, u: usize, v: usize) -> (InlineBuf<Face, 8>, u8) {
        let mut out = InlineBuf::new([0; 3]);
        let mut mask = 0u8;
        for &(f, label) in &self.vb[u] {
            if f.contains(&v) {
                out.push(f);
                mask |= if label == 0 { WALL } else { 1 << label };
            }
        }
        (out, mask)
    }

    #[cfg(test)]
    fn edge_mask(&self, faces: &[Face]) -> u8 {
        faces.iter().fold(0, |m, f| {
            let label = self.faces[f];
            m | if label == 0 { WALL } else { 1 << label }
        })
    }

    /// A canonical cut-plane vertex can represent the opposite endpoint image.
    /// Use that side's wall normal for the edge, without changing its node identity.
    fn edge_image_normal(&self, p: Point, toward: Point, normal: Point) -> Point {
        if !self.any_periodic || normal == [0.; 3] {
            return normal;
        }
        let [lo, hi] = self.bounds;
        let mut image = p;
        let mut changed = false;
        for a in 0..3 {
            if self.period[a].is_some() && p[a] == lo[a] && self.delta_axis(a, p[a], toward[a]) < 0.
            {
                image[a] = hi[a];
                changed = true;
            }
        }
        if !changed {
            normal
        } else {
            self.outward(image)
        }
    }

    fn edge_turn(&self, p: Point, n: Point, q: Point, m: Point) -> f64 {
        angle(
            self.edge_image_normal(p, q, n),
            self.edge_image_normal(q, p, m),
        )
    }

    #[cfg(test)]
    fn sag(&self, pu: Point, nu: Point, pv: Point, nv: Point) -> f64 {
        if dot(nu, nu) == 0. || dot(nv, nv) == 0. {
            return 0.;
        }
        norm(self.delta(pu, pv)) * self.edge_turn(pu, nu, pv, nv) / 6.
    }

    #[inline]
    fn sag_with_len(&self, pu: Point, nu: Point, pv: Point, nv: Point, len: f64) -> f64 {
        if dot(nu, nu) == 0. || dot(nv, nv) == 0. {
            return 0.;
        }
        len * self.edge_turn(pu, nu, pv, nv) / 6.
    }

    fn constraint_gradient(&self, field: &dyn crate::implicit::ScalarField, p: Point) -> Point {
        let [lo, hi] = self.bounds;
        let step = (0..3).map(|a| hi[a] - lo[a]).fold(0., f64::max) * 1e-5;
        field.gradient(p).unwrap_or_else(|| {
            std::array::from_fn(|a| {
                let mut lo = p;
                let mut hi = p;
                lo[a] -= step;
                hi[a] += step;
                (field.value(hi) - field.value(lo)) / (2. * step)
            })
        })
    }

    #[cfg(test)]
    fn sizes(&self, o: &Options, edges: &[[usize; 2]]) -> Result<Vec<f64>, String> {
        let with_lengths: Vec<([usize; 2], f64)> = edges
            .iter()
            .map(|&[u, v]| ([u, v], self.length(u, v)))
            .collect();
        self.sizes_with_lengths(o, &with_lengths)
    }

    fn sizes_with_lengths(
        &self,
        o: &Options,
        edges: &[([usize; 2], f64)],
    ) -> Result<Vec<f64>, String> {
        let tol = o.tolerance * SIZING_SAFETY;
        let mut size = vec![o.max_length; self.points.len()];
        if let Some(targets) = self.g.target_lengths(&self.points) {
            if targets.len() != size.len()
                || targets
                    .iter()
                    .any(|value| !value.is_finite() || *value <= 0.)
            {
                return Err("size_field must return finite positive lengths".into());
            }
            for (length, target) in size.iter_mut().zip(targets) {
                *length = length.min(target);
            }
        }
        // Flat patches and straight feature lines have zero curvature.
        // Endpoint subgradients across their junction are not a curvature metric.
        if self.g.halfspaces().is_none() {
            let constraints = self.g.constraints();
            for &([u, v], l) in edges {
                if self.masks[u] & self.masks[v] & WALL == 0 || !self.has_edge_face(u, v) {
                    continue;
                }
                let theta = if let Some(fields) = constraints {
                    let common = self.feature_mask(u) & self.feature_mask(v);
                    fields
                        .iter()
                        .enumerate()
                        .filter(|(j, _)| common & (1u64 << j) != 0)
                        .map(|(_, field)| {
                            angle(
                                unit(self.constraint_gradient(*field, self.points[u])),
                                unit(self.constraint_gradient(*field, self.points[v])),
                            )
                        })
                        .fold(0., f64::max)
                } else {
                    self.edge_turn(
                        self.points[u],
                        self.normals[u],
                        self.points[v],
                        self.normals[v],
                    )
                };
                let mut target = (6. * tol * l / theta.max(1e-12)).sqrt();
                let locked = self.locked(u, v);
                if locked.iter().filter(|&&x| x).count() == 1 {
                    // Curve chord: it sags with the curve's in-plane turning, which can far
                    // exceed the wall's where the wall meets the plane at a shallow angle.
                    let (t, s) = (self.curve_tangent(u, locked), self.curve_tangent(v, locked));
                    let turn = norm(cross(t, s)).atan2(dot(t, s).abs());
                    target = target.min((8. * tol * l / turn.max(1e-12)).sqrt());
                }
                for w in [u, v] {
                    size[w] = size[w].min(target);
                }
            }
        }
        if o.layers > 0. && self.g.band() {
            for ((s, &p), &mask) in size.iter_mut().zip(&self.points).zip(&self.masks) {
                if mask & WALL != 0 {
                    // Linear field across the sheet: thickness ~ band width / |grad|.
                    let g = norm(self.g.gradient(p));
                    if g > 0. {
                        *s = s.min(2. * self.threshold / g / o.layers);
                    }
                }
            }
        }
        let mut min_s = f64::INFINITY;
        let mut max_s = f64::NEG_INFINITY;
        for s in &mut size {
            *s = s.clamp(o.min_length, o.max_length);
            min_s = min_s.min(*s);
            max_s = max_s.max(*s);
        }
        if min_s == max_s {
            return Ok(size);
        }
        // Lipschitz gradation in one Dijkstra pass from the smallest sizes using a flat CSR graph.
        let n = self.points.len();
        let mut offsets = vec![0usize; n + 1];
        for &([u, v], _) in edges {
            offsets[u + 1] += 1;
            offsets[v + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let mut adj = vec![(0usize, 0.0f64); offsets[n]];
        let mut cursor = offsets[..n].to_vec();
        let grad = o.gradation;
        for &([u, v], l) in edges {
            let step = grad * l;
            adj[cursor[u]] = (v, step);
            cursor[u] += 1;
            adj[cursor[v]] = (u, step);
            cursor[v] += 1;
        }
        let mut heap: std::collections::BinaryHeap<_> = size
            .iter()
            .enumerate()
            .filter(|&(_, &h)| h < o.max_length)
            .map(|(v, &h)| std::cmp::Reverse((Ordered(h), v)))
            .collect();
        while let Some(std::cmp::Reverse((Ordered(h), v))) = heap.pop() {
            if h > size[v] {
                continue;
            }
            for &(w, step) in &adj[offsets[v]..offsets[v + 1]] {
                let limit = h + step;
                if limit < size[w] {
                    size[w] = limit;
                    heap.push(std::cmp::Reverse((Ordered(limit), w)));
                }
            }
        }
        Ok(size)
    }

    #[inline]
    fn worst(&self, tets: &[usize]) -> f64 {
        tets.iter().map(|&t| self.tet_mmg[t]).fold(1., f64::min)
    }

    fn add_tet(&mut self, t: [usize; 4]) -> usize {
        let q = mmg(self.tet_points(t, None));
        self.add_tet_with_mmg(t, q)
    }

    #[inline]
    fn add_tet_with_mmg(&mut self, t: [usize; 4], q: f64) -> usize {
        self.live_tetrahedra += 1;
        let i = self.tets.len();
        self.tets.push(t);
        self.alive.push(true);
        self.tet_mmg.push(q);
        for v in t {
            self.vt[v].push(i);
        }
        i
    }

    fn set_point(&mut self, v: usize, p: Point) {
        self.points[v] = p;
        self.refresh_vertex_tets(v);
    }

    fn refresh_vertex_tets(&mut self, v: usize) {
        for &t in &self.vt[v] {
            self.tet_mmg[t] = mmg(self.tet_points(self.tets[t], None));
        }
    }

    fn kill_tet(&mut self, t: usize) {
        self.live_tetrahedra -= 1;
        self.alive[t] = false;
        for v in self.tets[t] {
            self.vt[v].retain(|&s| s != t);
        }
    }

    fn add_vertex(&mut self, p: Point) -> usize {
        self.points.push(p);
        self.masks.push(0);
        if !self.features.is_empty() {
            self.features.push(0);
        }
        self.normals.push([0.; 3]);
        self.frozen.push(false);
        self.vt.push(Vec::new());
        self.vb.push(Vec::new());
        self.stamp.push(0);
        self.points.len() - 1
    }

    fn split(&mut self, u: usize, v: usize, guard: f64, during_sizing: bool) -> Option<usize> {
        let shell = self.shell_inline(u, v);
        if shell.is_empty() {
            return None;
        }
        let (bfaces, mask) = self.edge_faces_inline(u, v);
        let d = self.delta(self.points[u], self.points[v]);
        // Midpoint children are naturally worse than their parent; only reject slivers.
        let floor = (0.5 * self.worst(shell.as_slice()).min(guard))
            .max(self.g.minimum_quality())
            .max(1e-9);
        let level = if mask & WALL != 0 {
            self.level(self.points[u])
        } else {
            0.
        };
        let mut chosen = None;
        // Early sizing is followed by a full quality stage. Late error repair
        // only uses off-center insertion on the constrained wall/box curves.
        let positions: &[f64] = if during_sizing || (mask & WALL != 0 && mask & !WALL != 0) {
            &[0.5, 0.25, 0.75]
        } else {
            &[0.5]
        };
        let [lo, hi] = self.bounds;
        'positions: for &along in positions {
            let mid = self.wrap(std::array::from_fn(|a| self.points[u][a] + along * d[a]));
            let Some(target) = self.project(
                mid,
                mask,
                level,
                self.feature_mask(u) & self.feature_mask(v),
            ) else {
                continue;
            };
            // A deep concave sag can invert neighbours at full projection;
            // insert part of the way and finish projection after local repair.
            let offset = self.delta(mid, target);
            for fraction in [1., 0.75, 0.5, 0.25] {
                let p = self.wrap(std::array::from_fn(|a| mid[a] + fraction * offset[a]));
                // A wall midpoint off the cap curve must stay strictly inside.
                if self.any_periodic
                    && !(0..3).all(|a| {
                        self.period[a].is_none()
                            || (mask >> (2 + 2 * a)) & 3 != 0
                            || (p[a] > lo[a] && p[a] < hi[a])
                    })
                {
                    continue;
                }
                let mut planned = InlineBuf::<(usize, [usize; 4], [usize; 4], f64, f64), 16>::new(
                    (0, [0; 4], [0; 4], 0., 0.),
                );
                let mut valid = true;
                for &t in shell.as_slice() {
                    let tet = self.tets[t];
                    let [a, b] = bisect(tet, [v, u], usize::MAX);
                    let pa =
                        self.local(a.map(|i| if i == usize::MAX { p } else { self.points[i] }));
                    let qa = mmg(pa);
                    if qa < floor || !self.in_one_cell_local(pa, None, a, usize::MAX) {
                        valid = false;
                        break;
                    }
                    let pb =
                        self.local(b.map(|i| if i == usize::MAX { p } else { self.points[i] }));
                    let qb = mmg(pb);
                    if qb < floor || !self.in_one_cell_local(pb, None, b, usize::MAX) {
                        valid = false;
                        break;
                    }
                    planned.push((t, a, b, qa, qb));
                }
                if valid {
                    chosen = Some((p, fraction, planned));
                    break 'positions;
                }
            }
        }
        let (p, fraction, planned) = chosen?;
        let m = self.add_vertex(p);
        if !self.features.is_empty() {
            self.features[m] = self.feature_mask(u) & self.feature_mask(v);
        }
        if fraction < 1. {
            self.pending.push(m);
        }
        for &(t, a, b, qa, qb) in planned.as_slice() {
            self.kill_tet(t);
            self.add_tet_with_mmg(a.map(|i| if i == usize::MAX { m } else { i }), qa);
            self.add_tet_with_mmg(b.map(|i| if i == usize::MAX { m } else { i }), qb);
        }
        for &f in bfaces.as_slice() {
            let features = self.constraint_faces.as_ref().map_or(0, |faces| faces[&f]);
            let label = self.remove_face(f).unwrap();
            let c = f.into_iter().find(|&w| w != u && w != v).unwrap();
            self.add_feature_face([u, m, c], label, features);
            self.add_feature_face([m, v, c], label, features);
        }
        for w in [u, v, m] {
            self.refresh(w);
        }
        Some(m)
    }

    /// Plan a projected edge insertion and repair its entire incident cavity
    /// before changing the live mesh. Solver failure leaves the mesh untouched.
    fn split_coupled(
        &mut self,
        u: usize,
        v: usize,
        o: &Options,
        maximum: usize,
        stats: &mut Stats,
    ) -> Result<bool, String> {
        let Some(fields) = self.g.constraints() else {
            return Ok(false);
        };
        let features = self.feature_mask(u) & self.feature_mask(v);
        let shell = self.shell(u, v);
        if features == 0
            || shell.is_empty()
            || self.period.iter().any(Option::is_some)
            || self.live_tetrahedra + shell.len() > maximum
            || self.points.len() >= maximum
        {
            return Ok(false);
        }
        let bounds = self.g.bounds();
        let midpoint = std::array::from_fn(|a| (self.points[u][a] + self.points[v][a]) / 2.);
        let Some(target) = crate::projection::onto_constraints(
            fields,
            features,
            midpoint,
            self.locked(u, v),
            bounds,
        ) else {
            return Ok(false);
        };
        let m = self.points.len();
        let mut points = self.points.clone();
        points.push(target);
        let mut masks: Vec<_> = self
            .features
            .iter()
            .map(|&m| m as crate::implicit::intersection::ConstraintMask)
            .collect();
        masks.push(features as crate::implicit::intersection::ConstraintMask);
        let mut planned = Vec::new();
        let mut tets = Vec::new();
        for (i, &tet) in self.tets.iter().enumerate().filter(|(i, _)| self.alive[*i]) {
            if shell.contains(&i) {
                let a = tet.map(|n| if n == u { m } else { n });
                let b = tet.map(|n| if n == v { m } else { n });
                planned.push((i, a, b));
                tets.extend([a, b]);
            } else {
                tets.push(tet);
            }
        }
        let mut output = crate::implicit::intersection::Output {
            mesh: Mesh {
                points: points.clone(),
                tets,
                surface: Vec::new(),
            },
            parameters: points,
            constraints: masks,
            quality: Default::default(),
        };
        let cell = 0.25 * o.max_length;
        let options = crate::implicit::Options {
            bounds,
            cells: std::array::from_fn(|a| {
                ((bounds[1][a] - bounds[0][a]) / cell).round().max(1.) as usize
            }),
            minimum_quality: (0.5 * self.worst(&shell).min(o.quality_guard))
                .max(self.g.minimum_quality())
                .max(1e-9),
            max_tetrahedra: maximum,
            ..Default::default()
        };
        let mut moved = crate::implicit::intersection::project_neighborhoods(
            &mut output,
            &options,
            fields,
            &|p| p,
            &[vec![m]],
            None,
        )?;
        if moved == 0 {
            let seeds: Vec<_> = output
                .mesh
                .tets
                .iter()
                .filter(|t| t.contains(&m))
                .flat_map(|t| t.iter().copied())
                .collect();
            moved = crate::implicit::intersection::project_neighborhoods(
                &mut output,
                &options,
                fields,
                &|p| p,
                &[seeds],
                None,
            )?;
        }
        if moved == 0
            || planned.iter().flat_map(|(_, a, b)| [a, b]).any(|t| {
                let q = mmg(t.map(|n| output.mesh.points[n]));
                !q.is_finite() || q < options.minimum_quality
            })
        {
            return Ok(false);
        }
        let affected: Vec<_> = self
            .points
            .iter()
            .zip(&output.mesh.points)
            .enumerate()
            .filter_map(|(i, (a, b))| (a != b).then_some(i))
            .collect();
        stats.moves += affected.len();
        let bfaces = self.edge_faces(u, v);
        let new = self.add_vertex(output.mesh.points[m]);
        assert_eq!(new, m);
        self.features[m] = features;
        self.points = output.mesh.points;
        for (i, a, b) in planned {
            self.kill_tet(i);
            self.add_tet(a);
            self.add_tet(b);
        }
        for f in bfaces {
            let features = self.constraint_faces.as_ref().map_or(0, |faces| faces[&f]);
            let label = self.remove_face(f).unwrap();
            let c = f.into_iter().find(|&w| w != u && w != v).unwrap();
            self.add_feature_face([u, m, c], label, features);
            self.add_feature_face([m, v, c], label, features);
        }
        for w in &affected {
            self.refresh_vertex_tets(*w);
        }
        for w in affected.into_iter().chain([u, v, m]) {
            self.refresh(w);
        }
        self.check_budget(maximum)?;
        Ok(true)
    }

    /// Apply the existing guarded short-edge collapses, shortest first.
    fn coarsen_with_lengths(
        &mut self,
        edges: &[([usize; 2], f64)],
        size: &[f64],
        o: &Options,
    ) -> usize {
        let mut count = 0;
        let mut short: Vec<(f64, [usize; 2])> = edges
            .iter()
            .filter_map(|&([u, v], l)| {
                let r = l / (0.5 * (size[u] + size[v]));
                (r < COLLAPSE).then_some((r, [u, v]))
            })
            .collect();
        short.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (_, [u, v]) in short {
            if self.vt[u].is_empty() || self.vt[v].is_empty() || !self.has_edge(u, v) {
                continue;
            }
            let (remove, keep) = if self.masks[u].count_ones() <= self.masks[v].count_ones() {
                (u, v)
            } else {
                (v, u)
            };
            if self.collapse(remove, keep, size, o) || self.collapse(keep, remove, size, o) {
                count += 1;
            }
        }
        count
    }

    /// Merge `u` into `v`.
    fn collapse(&mut self, u: usize, v: usize, size: &[f64], o: &Options) -> bool {
        self.collapse_with_tolerance(u, v, size, o, None)
    }

    fn collapse_with_tolerance(
        &mut self,
        u: usize,
        v: usize,
        size: &[f64],
        o: &Options,
        tolerance: Option<f64>,
    ) -> bool {
        let (mu, mv) = (self.masks[u], self.masks[v]);
        if self.feature_mask(u) & !self.feature_mask(v) != 0 {
            return false;
        }
        // Defeaturing: both ends are crossings of the wall with the same box edge.
        let merging = self.merge_corners && mu == mv && mu.count_ones() >= 3;
        if !merging {
            if mu.count_ones() >= 3 || mu & !mv != 0 {
                return false;
            }
            // Coincident cuts may leave separate copies of the same corner a few
            // ulps apart. Collapse those through the normal link and quality checks;
            // freezing both would preserve a roundoff-width sliver forever.
            if self.frozen[u] {
                let same_corner = (self.g.halfspaces().is_some() || self.g.constraints().is_some())
                    && self.feature_mask(u) == self.feature_mask(v)
                    && self.feature_mask(u).count_ones() >= 2
                    && {
                        let [lo, hi] = self.bounds;
                        let roundoff =
                            64. * f64::EPSILON * (0..3).map(|a| hi[a] - lo[a]).fold(0., f64::max);
                        self.length(u, v) <= roundoff
                    };
                if !same_corner {
                    return false;
                }
            }
        } else if mu & !mv != 0 {
            return false;
        }
        let mut has_bface = false;
        let mut bface_mask = 0u8;
        if !self.vb[u].is_empty() {
            let [lo, hi] = self.bounds;
            for &(f, label) in &self.vb[u] {
                if f.contains(&v) {
                    has_bface = true;
                    bface_mask |= if label == 0 { WALL } else { 1 << label };
                } else {
                    let common = f
                        .iter()
                        .map(|&w| self.masks[if w == u { v } else { w }])
                        .fold(u8::MAX, |a, b| a & b);
                    let own = if label == 0 { 0 } else { 1 << label };
                    if common & !WALL & !own != 0 {
                        return false;
                    }
                    if label == 0 && self.any_periodic {
                        for a in 0..3 {
                            if self.period[a].is_some()
                                && f.iter().all(|&w| {
                                    let x = self.points[if w == u { v } else { w }][a];
                                    x == lo[a] || x == hi[a]
                                })
                            {
                                return false;
                            }
                        }
                    }
                }
            }
        }
        if merging && bface_mask & !WALL != mu & !WALL {
            return false;
        }
        if mu != 0 && bface_mask != mu && !merging {
            // A boundary vertex may only slide along its own patch or curve.
            return false;
        }
        if mu == 0 && has_bface {
            return false;
        }
        // Single pass over vt[u]: collect shell into reusable scratch, stamp ring
        // (s_ring) vs non-ring neighbors (s_u), and reject overlong edges early.
        let pv = self.points[v];
        let sv = size[v];
        let check_len = sv.is_finite();
        let (s_u, s_ring) = self.next_stamp_pair();
        self.shell_scratch.clear();
        for idx in 0..self.vt[u].len() {
            let t = self.vt[u][idx];
            let tet = self.tets[t];
            if tet.contains(&v) {
                self.shell_scratch.push(t);
                for w in tet {
                    if w != u && w != v {
                        if self.stamp[w] < s_u && check_len {
                            let lim = SPLIT * 0.5 * (sv + size[w]);
                            if lim < 1e150 {
                                if self.length_sq(v, w) > lim * lim {
                                    return false;
                                }
                            } else if self.length(v, w) > lim {
                                return false;
                            }
                        }
                        self.stamp[w] = s_ring;
                    }
                }
            } else {
                for w in tet {
                    if w != u && self.stamp[w] < s_u {
                        self.stamp[w] = s_u;
                        if check_len {
                            let lim = SPLIT * 0.5 * (sv + size[w]);
                            if lim < 1e150 {
                                if self.length_sq(v, w) > lim * lim {
                                    return false;
                                }
                            } else if self.length(v, w) > lim {
                                return false;
                            }
                        }
                    }
                }
            }
        }
        if self.shell_scratch.is_empty() {
            return false;
        }
        // Volume link condition: common neighbours of u and v must equal the shell ring.
        for &t in &self.vt[v] {
            for w in self.tets[t] {
                if self.stamp[w] == s_u {
                    return false;
                }
            }
        }
        // Surface link condition for non-merging collapses.
        if mu != 0 && !merging {
            let (sb_u, sb_opp) = self.next_stamp_pair();
            for &(f, _) in &self.vb[u] {
                if f.contains(&v) {
                    for w in f {
                        if w != u && w != v {
                            self.stamp[w] = sb_opp;
                        }
                    }
                } else {
                    for w in f {
                        if w != u && self.stamp[w] < sb_u {
                            self.stamp[w] = sb_u;
                        }
                    }
                }
            }
            for &(f, _) in &self.vb[v] {
                for w in f {
                    if self.stamp[w] == sb_u {
                        return false;
                    }
                }
            }
        }
        // Check quality and cell containment on surviving tets of u, caching (det, s) for commit.
        let before = self.worst(&self.vt[u]).min(o.quality_guard);
        let before_sq = before * before;
        self.trial_mmg.clear();
        for idx in 0..self.vt[u].len() {
            let t = self.vt[u][idx];
            let tet = self.tets[t];
            if tet.contains(&v) {
                continue;
            }
            let (q, _) = self.tet_points_moved(tet, u, pv);
            let Some(ds) = mmg_check_threshold(q, before, before_sq, false) else {
                return false;
            };
            if !self.in_one_cell_local(q, None, tet, usize::MAX) {
                return false;
            }
            self.trial_mmg.push(ds);
        }
        // Wall facets of `u` that land on a wall facet of `v`: the two sides
        // of a tongue one element thick, which the merge removes together.
        let mut pinched: Vec<Face> = Vec::new();
        if merging {
            for &(f, label) in &self.vb[u] {
                if f.contains(&v) {
                    continue;
                }
                let image = sorted(f.map(|i| if i == u { v } else { i }));
                let Some(&image_label) = self.faces.get(&image) else {
                    continue;
                };
                let between = self
                    .shell_scratch
                    .iter()
                    .any(|&t| f.iter().all(|w| self.tets[t].contains(w)));
                if label != 0 || image_label != 0 || !between {
                    return false;
                }
                pinched.push(f);
            }
            let (sb_u, sb_opp) = self.next_stamp_pair();
            for &(f, _) in &self.vb[u] {
                if f.contains(&v) || pinched.contains(&f) {
                    for w in f {
                        if w != u && w != v {
                            self.stamp[w] = sb_opp;
                        }
                    }
                } else {
                    for w in f {
                        if w != u && self.stamp[w] < sb_u {
                            self.stamp[w] = sb_u;
                        }
                    }
                }
            }
            for &(f, _) in &self.vb[v] {
                for w in f {
                    if self.stamp[w] == sb_u {
                        return false;
                    }
                }
            }
        }
        if mu & WALL != 0 && self.g.halfspaces().is_none() {
            let tol = o.tolerance * SIZING_SAFETY;
            let sw = self.next_stamp();
            for i in 0..self.vb[u].len() {
                let (f, label) = self.vb[u][i];
                if label != 0 || f.contains(&v) || (!pinched.is_empty() && pinched.contains(&f)) {
                    continue;
                }
                let pair = if f[0] == u {
                    [f[1], f[2]]
                } else if f[1] == u {
                    [f[0], f[2]]
                } else {
                    [f[0], f[1]]
                };
                for w in pair {
                    if self.masks[w] & WALL == 0 || self.stamp[w] == sw {
                        continue;
                    }
                    self.stamp[w] = sw;
                    let new_error = self.edge_error(
                        pv,
                        self.normals[v],
                        self.points[w],
                        self.normals[w],
                        self.feature_mask(v) & self.feature_mask(w),
                    );
                    if new_error > tol {
                        let old_error = self.edge_error(
                            self.points[u],
                            self.normals[u],
                            self.points[w],
                            self.normals[w],
                            self.feature_mask(u) & self.feature_mask(w),
                        );
                        if new_error > old_error {
                            return false;
                        }
                    }
                }
            }
        }
        if let Some(tolerance) = tolerance {
            for &(f, _) in &self.vb[u] {
                if f.contains(&v) || (!pinched.is_empty() && pinched.contains(&f)) {
                    continue;
                }
                let features = self.constraint_faces.as_ref().map_or(0, |faces| faces[&f]);
                let p = f.map(|n| self.points[if n == u { v } else { n }]);
                if self.facet_error(p, features) > tolerance {
                    return false;
                }
            }
        }
        let shell = std::mem::take(&mut self.shell_scratch);
        for &t in &shell {
            self.kill_tet(t);
        }
        self.shell_scratch = shell;
        let surviving = std::mem::take(&mut self.vt[u]);
        debug_assert_eq!(surviving.len(), self.trial_mmg.len());
        for (idx, t) in surviving.into_iter().enumerate() {
            let tet = self.tets[t].map(|i| if i == u { v } else { i });
            self.tets[t] = tet;
            self.vt[v].push(t);
            self.tet_mmg[t] = mmg_from_cached_ds(self.trial_mmg[idx]);
        }
        let mut boundary_neighbors = InlineBuf::<usize, 16>::new(0);
        if mu != 0 {
            let sr = self.next_stamp();
            for (f, _) in std::mem::take(&mut self.vb[u]) {
                for w in f {
                    if w != u && w != v && self.stamp[w] != sr {
                        self.stamp[w] = sr;
                        boundary_neighbors.push(w);
                    }
                }
                if f.contains(&v) {
                    self.remove_face(f);
                    continue;
                }
                if !pinched.is_empty() && pinched.contains(&f) {
                    self.remove_face(f);
                    self.remove_face(sorted(f.map(|i| if i == u { v } else { i })));
                    continue;
                }
                let features = self.constraint_faces.as_ref().map_or(0, |faces| faces[&f]);
                let label = self.remove_face(f).unwrap_or(0);
                self.add_feature_face(f.map(|i| if i == u { v } else { i }), label, features);
            }
        }
        self.masks[u] = 0;
        for &w in boundary_neighbors.as_slice() {
            self.refresh_topology(w);
        }
        self.refresh(v);
        true
    }

    /// Whether the wall facets around `v` lie within `tolerance` of the wall
    /// as the final gate measures them where `v` decides it: at `v`, at their
    /// centroids and at the midpoints of the edges of `v`, held in their box
    /// planes where the gate holds them. The edges opposite to `v` stay where
    /// they are wherever `v` goes.
    fn near_wall(&self, v: usize, tolerance: f64) -> Result<bool, String> {
        // Boundary keys are sorted. Take the winding from the incident tet.
        let mut wall = Vec::new();
        for &t in &self.vt[v] {
            for face in crate::tet_faces(&self.tets[t]) {
                if face.contains(&v) && self.faces.get(&sorted(face)) == Some(&0) {
                    wall.push(face);
                }
            }
        }
        let triangles: Vec<_> = wall
            .iter()
            .map(|f| self.local(f.map(|i| self.points[i])))
            .collect();
        if self.g.outward_facets(&triangles).contains(&false) {
            self.g.check()?;
            return Ok(false);
        }
        self.fits_wall(&[v], &wall, |a, b| a == v || b == v, tolerance)
    }

    /// Whether `vertices` and `facets` lie within `tolerance` of the wall at
    /// the samples and by the measure of the final gate. Of the edges of the
    /// facets, those that `moved` names are sampled, once each.
    fn fits_wall(
        &self,
        vertices: &[usize],
        facets: &[Face],
        moved: impl Fn(usize, usize) -> bool,
        tolerance: f64,
    ) -> Result<bool, String> {
        let lock = |u: usize, w: usize| {
            if self.g.holds_samples() {
                self.held(u, w)
            } else {
                [false; 3]
            }
        };
        let mut samples: Vec<_> = vertices
            .iter()
            .map(|&v| (self.points[v], lock(v, v)))
            .collect();
        let mut sampled: Vec<[usize; 2]> = Vec::new();
        for f in facets {
            let p = self.local(f.map(|n| self.points[n]));
            samples.push((
                std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.),
                [false; 3],
            ));
            for (i, j) in [(0, 1), (1, 2), (0, 2)] {
                let edge = [f[i].min(f[j]), f[i].max(f[j])];
                if !moved(f[i], f[j]) || sampled.contains(&edge) {
                    continue;
                }
                sampled.push(edge);
                samples.push((
                    std::array::from_fn(|a| 0.5 * (p[i][a] + p[j][a])),
                    lock(f[i], f[j]),
                ));
            }
        }
        // Local simplices can extend outside the fundamental cell.
        let [lo, hi] = self.g.bounds();
        for (p, _) in &mut samples {
            for a in 0..3 {
                if let Some(period) = self.period[a]
                    && (p[a] < lo[a] || p[a] > hi[a])
                {
                    p[a] = lo[a] + (p[a] - lo[a]).rem_euclid(period);
                }
            }
        }
        // A failed evaluation is not a facet off the wall: the caller stops.
        let distances = self.g.gate_distances(&samples, self.threshold, tolerance)?;
        Ok(distances.iter().all(|&d| d <= tolerance))
    }

    /// Whether collapsing `u` onto `v` lays a boundary facet of `u` entirely
    /// in a box plane other than its own, where it would read as a cap.
    fn folds_into_plane(&self, u: usize, v: usize) -> bool {
        self.vb[u].iter().any(|&(f, label)| {
            if f.contains(&v) {
                return false;
            }
            let common = f
                .iter()
                .map(|&w| self.masks[if w == u { v } else { w }])
                .fold(u8::MAX, |a, b| a & b);
            let own = if label == 0 { 0 } else { 1 << label };
            common & !WALL & !own != 0
        })
    }

    /// Ordered ring of an interior edge's shell (size 3..=7); None for boundary edges or odd shells.
    fn ring_fixed(&self, u: usize, v: usize, shell: &[usize]) -> Option<([usize; 7], usize)> {
        let n = shell.len();
        debug_assert!((3..=7).contains(&n));
        let mut pairs = [[0usize; 2]; 7];
        for (idx, &t) in shell.iter().enumerate() {
            let mut k = 0;
            for w in self.tets[t] {
                if w != u && w != v {
                    pairs[idx][k] = w;
                    k += 1;
                }
            }
            if k != 2 {
                return None;
            }
        }
        let mut ring = [0usize; 7];
        ring[0] = pairs[0][0];
        ring[1] = pairs[0][1];
        let mut ring_len = 2;
        let mut used = [false; 7];
        used[0] = true;
        while ring_len < n {
            let last = ring[ring_len - 1];
            let next =
                (0..n).find(|&i| !used[i] && (pairs[i][0] == last || pairs[i][1] == last))?;
            used[next] = true;
            ring[ring_len] = if pairs[next][0] == last {
                pairs[next][1]
            } else {
                pairs[next][0]
            };
            ring_len += 1;
        }
        let closing = (0..n).find(|&i| !used[i])?;
        let first = ring[0];
        let last = ring[n - 1];
        if !((pairs[closing][0] == first && pairs[closing][1] == last)
            || (pairs[closing][0] == last && pairs[closing][1] == first))
        {
            return None;
        }
        Some((ring, n))
    }

    /// Replace an interior edge shell by the best triangulation of its ring.
    fn remove_edge(&mut self, u: usize, v: usize) -> bool {
        if self.has_edge_face(u, v) {
            return false;
        }
        let shell = self.shell_inline(u, v);
        let n = shell.len();
        if !(3..=7).contains(&n) {
            return false;
        }
        let Some((ring, _)) = self.ring_fixed(u, v, shell.as_slice()) else {
            return false;
        };
        let before = self.worst(shell.as_slice());
        let threshold = before + 1e-6;
        if n == 3 {
            // Fast path for the 3-2 swap: a 3-vertex ring has a unique triangulation.
            let [a, b, c] = [ring[0], ring[1], ring[2]];
            let mut tu = [a, b, c, u];
            let pu = self.tet_points(tu, None);
            let (qu, mut du) = mmg_abs_with_det(pu);
            if du == 0. || qu <= threshold {
                return false;
            }
            let mut tv = [a, b, c, v];
            let pv = self.tet_points(tv, None);
            let (qv, mut dv) = mmg_abs_with_det(pv);
            if du * dv >= 0. || qv <= threshold {
                return false;
            }
            if du < 0. {
                tu.swap(1, 2);
                du = -du;
            }
            if dv < 0. {
                tv.swap(1, 2);
                dv = -dv;
            }
            let old: f64 = shell
                .as_slice()
                .iter()
                .map(|&t| determinant(self.tet_points(self.tets[t], None)).abs())
                .sum();
            if ((du + dv) - old).abs() > 1e-9 * old {
                return false;
            }
            for &t in shell.as_slice() {
                self.kill_tet(t);
            }
            self.add_tet_with_mmg(tu, qu);
            self.add_tet_with_mmg(tv, qv);
            return true;
        }
        let Some((_, new)) = self.fill_with_threshold(&ring[..n], u, v, threshold) else {
            return false;
        };
        let old: f64 = shell
            .as_slice()
            .iter()
            .map(|&t| determinant(self.tet_points(self.tets[t], None)).abs())
            .sum();
        let new_vol: f64 = new.as_slice().iter().map(|&(_, _, abs_det)| abs_det).sum();
        if (new_vol - old).abs() > 1e-9 * old {
            return false;
        }
        for &t in shell.as_slice() {
            self.kill_tet(t);
        }
        for &(t, q, _) in new.as_slice() {
            self.add_tet_with_mmg(t, q);
        }
        true
    }

    /// 2-3 swap across an interior face shared by two tetrahedra.
    fn swap_face(&mut self, t: usize, i: usize) -> bool {
        let tet = self.tets[t];
        let d = tet[i];
        let face = match i {
            0 => [tet[1], tet[2], tet[3]],
            1 => [tet[0], tet[2], tet[3]],
            2 => [tet[0], tet[1], tet[3]],
            _ => [tet[0], tet[1], tet[2]],
        };
        let [a, b, c] = face;
        if self.masks[a] != 0
            && self.masks[b] != 0
            && self.masks[c] != 0
            && self.faces.contains_key(&sorted(face))
        {
            return false;
        }
        let Some(&s) = self.vt[a]
            .iter()
            .find(|&&s| s != t && self.tets[s].contains(&b) && self.tets[s].contains(&c))
        else {
            return false;
        };
        let Some(e) = self.tets[s]
            .into_iter()
            .find(|&w| w != a && w != b && w != c)
        else {
            return false;
        };
        if self.has_edge(d, e) {
            return false;
        }
        let threshold = self.tet_mmg[t].min(self.tet_mmg[s]) + 1e-6;
        let mut new = [([0usize; 4], 0.0f64); 3];
        let mut new_vol = 0_f64;
        for (k, [x, y]) in [[a, b], [b, c], [c, a]].into_iter().enumerate() {
            let mut ntet = [x, y, d, e];
            let pts = self.tet_points(ntet, None);
            let (q, det) = mmg_abs_with_det(pts);
            if det == 0. || q <= threshold {
                return false;
            }
            if det < 0. {
                ntet.swap(0, 1);
            }
            new_vol += det.abs();
            new[k] = (ntet, q);
        }
        // The three new tetrahedra must exactly fill the old pair.
        let old = determinant(self.tet_points(self.tets[t], None)).abs()
            + determinant(self.tet_points(self.tets[s], None)).abs();
        if (new_vol - old).abs() > 1e-9 * old {
            return false;
        }
        self.kill_tet(t);
        self.kill_tet(s);
        for (tet, q) in new {
            self.add_tet_with_mmg(tet, q);
        }
        true
    }

    /// Swap the diagonal of two facets on the same boundary patch to improve
    /// the worst incident element. A flat box cap keeps its geometry exactly.
    /// On the implicit wall the new facets must stay within `tolerance`.
    ///
    /// The elements around the edge are replaced by the best triangulation of
    /// the fan they form. A single flat element lying on the wall is removed.
    /// The solid changes by the volume between the two pairs of facets.
    fn swap_boundary_edge(&mut self, u: usize, v: usize, tolerance: f64) -> Result<bool, String> {
        let (old, _) = self.edge_faces_inline(u, v);
        if old.len() != 2 || self.constraint_faces.is_some() || self.g.halfspaces().is_some() {
            return Ok(false);
        }
        let [f0, f1] = [old.as_slice()[0], old.as_slice()[1]];
        let label = self.faces[&f0];
        if label != self.faces[&f1] {
            return Ok(false);
        }
        // Both sides of a periodic cap belong to the same edge shell.
        if label != 0 && self.period[usize::from(label - 2) / 2].is_some() {
            return Ok(false);
        }
        let apex = |f: &Face| f.iter().copied().find(|&w| w != u && w != v);
        let (Some(c), Some(d)) = (apex(&f0), apex(&f1)) else {
            return Ok(false);
        };
        // A new implicit wall edge must not become a box edge.
        if label == 0 && self.masks[c] & self.masks[d] & !WALL != 0 {
            return Ok(false);
        }
        let shell = self.shell_inline(u, v);
        let n = shell.len();
        if !(1..=6).contains(&n) {
            return Ok(false);
        }
        // The fan from one wall facet to the other.
        let mut fan = [0usize; 7];
        fan[0] = c;
        let mut fan_len = 1usize;
        let mut used = [false; 6];
        while fan_len <= n {
            let last = fan[fan_len - 1];
            let mut found = None;
            for (i, &t) in shell.as_slice().iter().enumerate() {
                if used[i] {
                    continue;
                }
                let mut rest = [0usize; 2];
                let mut k = 0;
                for w in self.tets[t] {
                    if w != u && w != v {
                        rest[k] = w;
                        k += 1;
                    }
                }
                if k == 2 {
                    if rest[0] == last {
                        found = Some((i, rest[1]));
                        break;
                    } else if rest[1] == last {
                        found = Some((i, rest[0]));
                        break;
                    }
                }
            }
            let Some((i, next)) = found else {
                return Ok(false);
            };
            used[i] = true;
            fan[fan_len] = next;
            fan_len += 1;
        }
        if fan[n] != d {
            return Ok(false);
        }
        let before = self.worst(shell.as_slice());
        let new = if n == 1 {
            // The other two faces of the element become the wall.
            if before >= SLIVER_EDGES
                || self.has_edge_face(c, d)
                || self.vt[u].len() < 2
                || self.vt[v].len() < 2
            {
                return Ok(false);
            }
            InlineBuf::new(([0; 4], 0., 0.))
        } else {
            if self.has_edge(c, d) {
                return Ok(false);
            }
            let Some((_, new)) = self.fill_with_threshold(&fan[..=n], u, v, before + 1e-6) else {
                return Ok(false);
            };
            if self.any_periodic
                && new
                    .as_slice()
                    .iter()
                    .any(|&(t, _, _)| !self.in_one_cell([None; 4], t, usize::MAX))
            {
                return Ok(false);
            }
            new
        };
        // Where the solid is convex along the edge, the new facets cut the
        // element between the two diagonals off it and the fan fills the rest.
        // Along a reentrant edge they would pass outside and the fan overlap.
        let solid: f64 = shell
            .as_slice()
            .iter()
            .map(|&t| determinant(self.tet_points(self.tets[t], None)).abs())
            .sum();
        let cut = determinant(self.tet_points([u, v, c, d], None)).abs();
        let new_vol: f64 = new.as_slice().iter().map(|&(_, _, abs_det)| abs_det).sum();
        if (new_vol + cut - solid).abs() > 1e-9 * solid {
            return Ok(false);
        }
        // The four other edges of the new facets stay where they are.
        let facets = [sorted([u, c, d]), sorted([v, c, d])];
        if label == 0
            && !self.fits_wall(
                &[],
                &facets,
                |a, b| [a, b] == [c, d] || [a, b] == [d, c],
                tolerance,
            )?
        {
            return Ok(false);
        }
        for &t in shell.as_slice() {
            self.kill_tet(t);
        }
        for &(t, q, _) in new.as_slice() {
            self.add_tet_with_mmg(t, q);
        }
        for f in [f0, f1] {
            self.remove_face(f);
        }
        for f in facets {
            self.add_feature_face(f, label, 0);
        }
        for w in [u, v, c, d] {
            self.refresh(w);
        }
        Ok(true)
    }

    /// Best triangulation of the polygon `ring` joined to `u` and `v`, which
    /// lie on either side of it, pruning any subproblem that cannot beat `threshold`.
    /// Returns its worst quality and oriented elements `(tet, mmg, |det|)` only when
    /// the root strictly exceeds `threshold`.
    fn fill_with_threshold(
        &self,
        ring: &[usize],
        u: usize,
        v: usize,
        threshold: f64,
    ) -> Option<(f64, InlineBuf<FillTet, 12>)> {
        let n = ring.len();
        let oriented = |a: usize, b: usize, c: usize| -> Option<[FillTet; 2]> {
            let mut tu = [a, b, c, u];
            let (qu, du) = mmg_abs_with_det(self.tet_points(tu, None));
            if du == 0. {
                return None;
            }
            let mut tv = [a, b, c, v];
            let (qv, dv) = mmg_abs_with_det(self.tet_points(tv, None));
            if du * dv >= 0. {
                return None;
            }
            if du < 0. {
                tu.swap(1, 2);
            }
            if dv < 0. {
                tv.swap(1, 2);
            }
            Some([(tu, qu, du.abs()), (tv, qv, dv.abs())])
        };
        // Dynamic programming over polygon triangulations, maximizing the worst quality
        // with early pruning at `threshold` and per-pole rejection.
        if n <= 8 {
            let mut best = [[threshold; 8]; 8];
            let mut split = [[usize::MAX; 8]; 8];
            for i in 0..n - 1 {
                best[i][i + 1] = f64::INFINITY;
            }
            for gap in 2..n {
                for i in 0..n - gap {
                    let j = i + gap;
                    let mut cur = best[i][j];
                    for k in i + 1..j {
                        let bound = best[i][k].min(best[k][j]);
                        if bound <= cur {
                            continue;
                        }
                        let (a, b, c) = (ring[i], ring[k], ring[j]);
                        let (qu, du) = mmg_abs_with_det(self.tet_points([a, b, c, u], None));
                        if du == 0. || qu <= cur {
                            continue;
                        }
                        let (qv, dv) = mmg_abs_with_det(self.tet_points([a, b, c, v], None));
                        if du * dv >= 0. || qv <= cur {
                            continue;
                        }
                        let value = bound.min(qu).min(qv);
                        if value > cur {
                            cur = value;
                            split[i][j] = k;
                        }
                    }
                    best[i][j] = cur;
                }
            }
            if split[0][n - 1] == usize::MAX || best[0][n - 1] <= threshold {
                return None;
            }
            let mut new = InlineBuf::new(([0; 4], 0., 0.));
            let mut stack = [(0usize, 0usize); 16];
            let mut sp = 1usize;
            stack[0] = (0, n - 1);
            while sp > 0 {
                sp -= 1;
                let (i, j) = stack[sp];
                if j - i < 2 {
                    continue;
                }
                let k = split[i][j];
                if k == usize::MAX {
                    return None;
                }
                let [tu, tv] = oriented(ring[i], ring[k], ring[j])?;
                new.push(tu);
                new.push(tv);
                stack[sp] = (i, k);
                sp += 1;
                stack[sp] = (k, j);
                sp += 1;
            }
            return Some((best[0][n - 1], new));
        }
        let mut best = vec![vec![threshold; n]; n];
        let mut split = vec![vec![usize::MAX; n]; n];
        for i in 0..n - 1 {
            best[i][i + 1] = f64::INFINITY;
        }
        for gap in 2..n {
            for i in 0..n - gap {
                let j = i + gap;
                let mut cur = best[i][j];
                for k in i + 1..j {
                    let bound = best[i][k].min(best[k][j]);
                    if bound <= cur {
                        continue;
                    }
                    let (a, b, c) = (ring[i], ring[k], ring[j]);
                    let (qu, du) = mmg_abs_with_det(self.tet_points([a, b, c, u], None));
                    if du == 0. || qu <= cur {
                        continue;
                    }
                    let (qv, dv) = mmg_abs_with_det(self.tet_points([a, b, c, v], None));
                    if du * dv >= 0. || qv <= cur {
                        continue;
                    }
                    let value = bound.min(qu).min(qv);
                    if value > cur {
                        cur = value;
                        split[i][j] = k;
                    }
                }
                best[i][j] = cur;
            }
        }
        if split[0][n - 1] == usize::MAX || best[0][n - 1] <= threshold {
            return None;
        }
        let mut new = InlineBuf::new(([0; 4], 0., 0.));
        let mut stack = vec![(0, n - 1)];
        while let Some((i, j)) = stack.pop() {
            if j - i < 2 {
                continue;
            }
            let k = split[i][j];
            if k == usize::MAX {
                return None;
            }
            let [tu, tv] = oriented(ring[i], ring[k], ring[j])?;
            new.push(tu);
            new.push(tv);
            stack.push((i, k));
            stack.push((k, j));
        }
        Some((best[0][n - 1], new))
    }

    fn relocate(&mut self, v: usize, o: &Options) -> bool {
        let mask = self.masks[v];
        if self.frozen[v] || self.vt[v].is_empty() {
            return false;
        }
        let p = self.points[v];
        let s = self.next_stamp();
        let mut sum = [0.; 3];
        let mut count = 0usize;
        for &t in &self.vt[v] {
            for w in self.tets[t] {
                if w != v && self.stamp[w] != s {
                    self.stamp[w] = s;
                    let d = self.delta(p, self.points[w]);
                    sum[0] += d[0];
                    sum[1] += d[1];
                    sum[2] += d[2];
                    count += 1;
                }
            }
        }
        let half_inv = 0.5 / count as f64;
        let mut target: Point = [
            p[0] + sum[0] * half_inv,
            p[1] + sum[1] * half_inv,
            p[2] + sum[2] * half_inv,
        ];
        if mask & WALL != 0 {
            let n = self.normals[v];
            let d = sub(target, p);
            let dn = dot(d, n);
            target = [
                p[0] + d[0] - dn * n[0],
                p[1] + d[1] - dn * n[1],
                p[2] + d[2] - dn * n[2],
            ];
        }
        let smooth_free =
            mask == 0 && self.g.constraints().is_none() && self.g.halfspaces().is_none();
        let q = if smooth_free {
            let [lo, hi] = self.bounds;
            if (0..3).all(|a| target[a] >= lo[a] && target[a] <= hi[a]) {
                target
            } else {
                return false;
            }
        } else {
            let level = if mask & WALL != 0 { self.level(p) } else { 0. };
            let Some(q) = self.project(target, mask, level, self.feature_mask(v)) else {
                return false;
            };
            q
        };
        let before = self.worst(&self.vt[v]);
        let floor = before.min(o.quality_guard);
        let floor_sq = floor * floor;
        self.trial_mmg.clear();
        for idx in 0..self.vt[v].len() {
            let t = self.vt[v][idx];
            let tet = self.tets[t];
            let (pts, moved_idx) = self.tet_points_moved(tet, v, q);
            let Some(ds) = mmg_check_threshold(pts, floor, floor_sq, true) else {
                return false;
            };
            if !self.in_one_cell_local(pts, Some(moved_idx), tet, v) {
                return false;
            }
            self.trial_mmg.push(ds);
        }
        let mut known_normal = None;
        if mask & WALL != 0 && self.g.halfspaces().is_none() {
            let n = self.outward(q);
            known_normal = Some(n);
            let tol = o.tolerance * SIZING_SAFETY;
            let sw = self.next_stamp();
            for i in 0..self.vb[v].len() {
                let (f, label) = self.vb[v][i];
                if label != 0 {
                    continue;
                }
                for w in f {
                    if w == v || self.masks[w] & WALL == 0 || self.stamp[w] == sw {
                        continue;
                    }
                    self.stamp[w] = sw;
                    let features = self.feature_mask(v) & self.feature_mask(w);
                    let new_error =
                        self.edge_error(q, n, self.points[w], self.normals[w], features);
                    if new_error > tol {
                        let old_error = self.edge_error(
                            p,
                            self.normals[v],
                            self.points[w],
                            self.normals[w],
                            features,
                        );
                        if new_error > old_error {
                            return false;
                        }
                    }
                }
            }
        }
        self.points[v] = q;
        for (idx, &t) in self.vt[v].iter().enumerate() {
            self.tet_mmg[t] = mmg_from_cached_ds(self.trial_mmg[idx]);
        }
        if self.g.halfspaces().is_none() && self.g.constraints().is_none() {
            if mask & WALL != 0 {
                self.normals[v] = known_normal.unwrap_or_else(|| self.outward(q));
            }
        } else {
            self.refresh_inner(v, true, known_normal);
        }
        true
    }

    fn edge_error(&self, p: Point, n: Point, q: Point, m: Point, features: u64) -> f64 {
        let [lo, hi] = self.bounds;
        let locked = std::array::from_fn(|a| {
            let p_cap = p[a] == lo[a] || p[a] == hi[a];
            let q_cap = q[a] == lo[a] || q[a] == hi[a];
            p_cap && q_cap && (p[a] == q[a] || self.period[a].is_some())
        });
        let delta = self.delta(p, q);
        if self.g.constraints().is_none() {
            let sag = self.sag_with_len(p, n, q, m, norm(delta));
            // Near a tangent cap, a small 3D wall error can hide a much larger
            // error of its trace. Collapse and relocation must preserve that trace.
            return if locked[0] || locked[1] || locked[2] {
                let midpoint = std::array::from_fn(|a| p[a] + 0.5 * delta[a]);
                sag.max(self.distance(midpoint, locked))
            } else {
                sag
            };
        }
        let midpoint = std::array::from_fn(|a| p[a] + 0.5 * delta[a]);
        self.constraint_distance(midpoint, locked, features)
    }

    fn constraint_distance(&self, p: Point, locked: [bool; 3], features: u64) -> f64 {
        match self.g.constraints() {
            Some(fields) if features != 0 => {
                crate::projection::constraint_distance(fields, features, p, locked, self.bounds)
            }
            _ => self.distance(p, locked),
        }
    }

    #[inline]
    fn wrap_sample(&self, mut p: Point) -> Point {
        if !self.any_periodic {
            return p;
        }
        let [lo, hi] = self.bounds;
        for a in 0..3 {
            if let Some(period) = self.period[a]
                && (p[a] < lo[a] || p[a] > hi[a])
            {
                p[a] = lo[a] + (p[a] - lo[a]).rem_euclid(period);
            }
        }
        p
    }

    /// First-order wall distance moving only along unlocked axes: a chord in a box
    /// plane must follow the wall/plane curve inside that plane.
    fn distance(&self, p: Point, locked: [bool; 3]) -> f64 {
        // Local simplices can extend outside the fundamental cell. Evaluate
        // their actual periodic image, preserving a join's one-sided normal.
        let p = self.wrap_sample(p);
        let (raw, mut g) = self.g.value_and_gradient(p);
        let r = if self.g.band() {
            (raw.abs() - self.threshold).abs()
        } else {
            raw.abs()
        };
        if r == 0. {
            return 0.;
        }
        for a in 0..3 {
            if locked[a] {
                g[a] = 0.;
            }
        }
        r / norm(g)
    }

    fn eval_batch_distances(&self, points: &[Point], locked: &[[bool; 3]]) -> Vec<f64> {
        let n = points.len();
        if n == 0 {
            return Vec::new();
        }
        let band = self.g.band();
        let threshold = self.threshold;
        let compute_d = |raw: f64, mut g: Point, lock: [bool; 3]| -> f64 {
            let r = if band {
                (raw.abs() - threshold).abs()
            } else {
                raw.abs()
            };
            if r == 0. {
                return 0.;
            }
            for a in 0..3 {
                if lock[a] {
                    g[a] = 0.;
                }
            }
            r / norm(g)
        };
        if !self.any_periodic {
            let (values, gradients) = self.g.values_and_gradients(points);
            return values
                .into_iter()
                .zip(gradients)
                .zip(locked)
                .map(|((raw, g), &lock)| compute_d(raw, g, lock))
                .collect();
        }
        // Keep canonical points in one contiguous batch so Geometry::values_and_gradients
        // stays on the fused field batch path, while upper-cap seam points evaluate directly.
        let hi = self.bounds[1];
        let is_hi = |p: Point| (0..3).any(|a| self.period[a].is_some() && p[a] == hi[a]);
        let mut out = vec![0.0; n];
        let mut canon_idx = Vec::with_capacity(n);
        let mut canon_pts = Vec::with_capacity(n);
        let mut hi_idx = Vec::new();
        for (i, &p) in points.iter().enumerate() {
            if is_hi(p) {
                hi_idx.push(i);
            } else {
                canon_idx.push(i);
                canon_pts.push(p);
            }
        }
        if !canon_pts.is_empty() {
            let (values, gradients) = self.g.values_and_gradients(&canon_pts);
            for ((&i, raw), g) in canon_idx.iter().zip(values).zip(gradients) {
                out[i] = compute_d(raw, g, locked[i]);
            }
        }
        for i in hi_idx {
            let (raw, g) = self.g.value_and_gradient(points[i]);
            out[i] = compute_d(raw, g, locked[i]);
        }
        out
    }

    /// Box axes held by both ends of an edge.
    fn locked(&self, u: usize, v: usize) -> [bool; 3] {
        let shared = self.masks[u] & self.masks[v];
        std::array::from_fn(|a| (shared >> (2 + 2 * a)) & 3 != 0)
    }

    /// Box axes that the final gate holds for a sample of the edge: those of
    /// the box planes both ends lie in, by their coordinates.
    fn held(&self, u: usize, v: usize) -> [bool; 3] {
        let [lo, hi] = self.bounds;
        let (p, q) = (self.points[u], self.points[v]);
        let labelled = self.locked(u, v);
        std::array::from_fn(|a| {
            let on = |x: f64| x == lo[a] || x == hi[a];
            labelled[a] || (on(p[a]) && on(q[a]) && (p[a] == q[a] || self.period[a].is_some()))
        })
    }

    /// Unit tangent of the wall/plane curve through a curve vertex.
    fn curve_tangent(&self, v: usize, locked: [bool; 3]) -> Point {
        let a = (0..3).find(|&a| locked[a]).unwrap_or(0);
        let mut n = [0.; 3];
        n[a] = 1.;
        unit(cross(self.normals[v], n))
    }

    fn check_budget(&self, maximum: usize) -> Result<(), String> {
        if self.live_tetrahedra > maximum {
            return Err(format!(
                "adaptation exceeded max_tetrahedra: {} > {maximum}",
                self.live_tetrahedra
            ));
        }
        Ok(())
    }

    /// Complete a wall/cap projection together with a nearby cap-only move.
    /// A thin cap triangle can make the wall move impossible for every interior
    /// apex. Search a bounded set of in-plane displacements before adding cells.
    /// Periodic copies are already one vertex here, so both stars move together.
    fn settle_with_cap_neighbor(&mut self, v: usize, target: Point, guard: f64) -> bool {
        let plane = self.masks[v] & !WALL;
        if plane.count_ones() != 1 || self.feature_mask(v) != 0 {
            return false;
        }
        let mut neighbors: Vec<usize> = self
            .adjacent(v)
            .into_iter()
            .filter(|&w| self.masks[w] == plane && self.feature_mask(w) == 0)
            .collect();
        neighbors.sort_by(|&a, &b| {
            self.length(v, a)
                .total_cmp(&self.length(v, b))
                .then(a.cmp(&b))
        });
        let axes: Vec<usize> = (0..3).filter(|a| (plane >> (2 + 2 * a)) & 3 == 0).collect();
        for w in neighbors.into_iter().take(4) {
            let mut support = self.vt[v].clone();
            support.extend(&self.vt[w]);
            support.sort_unstable();
            support.dedup();
            let floor = (0.5 * self.worst(&support).min(guard))
                .max(self.g.minimum_quality())
                .max(1e-6);
            let radius = 0.25
                * self.vt[w]
                    .iter()
                    .flat_map(|&t| {
                        let tet = self.tets[t];
                        [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
                            .map(|(a, b)| self.length(tet[a], tet[b]))
                    })
                    .fold(0., f64::max);
            let mut best = None;
            let mut best_quality = floor;
            for halvings in 0..7 {
                let step = radius * 0.5f64.powi(halvings);
                for [dx, dy] in [
                    [1., 0.],
                    [-1., 0.],
                    [0., 1.],
                    [0., -1.],
                    [1., 1.],
                    [1., -1.],
                    [-1., 1.],
                    [-1., -1.],
                ] {
                    let mut cap = self.points[w];
                    cap[axes[0]] += step * dx;
                    cap[axes[1]] += step * dy;
                    if !self.g.contains(cap) || self.g.residual(cap, self.threshold) > 0. {
                        continue;
                    }
                    let quality = support
                        .iter()
                        .map(|&t| {
                            mmg(self.local(self.tets[t].map(|node| {
                                if node == v {
                                    target
                                } else if node == w {
                                    cap
                                } else {
                                    self.points[node]
                                }
                            })))
                        })
                        .fold(1., f64::min);
                    if quality > best_quality {
                        best_quality = quality;
                        best = Some(cap);
                    }
                }
            }
            if let Some(cap) = best {
                self.points[v] = target;
                self.points[w] = cap;
                self.refresh_vertex_tets(v);
                self.refresh_vertex_tets(w);
                self.refresh(v);
                self.refresh(w);
                return true;
            }
        }
        false
    }

    /// Move partially inserted wall vertices onto the surface where now valid.
    fn recover_pending(
        &mut self,
        o: &Options,
        maximum: usize,
        stats: &mut Stats,
    ) -> Result<bool, String> {
        let geometry = self.g;
        let Some(fields) = geometry.constraints() else {
            return Ok(false);
        };
        if self.pending.is_empty() || self.period.iter().any(Option::is_some) {
            return Ok(false);
        }
        let mut scored: Vec<(f64, usize)> = self
            .pending
            .iter()
            .map(|&v| {
                let d = self.constraint_distance(
                    self.points[v],
                    std::array::from_fn(|a| (self.masks[v] >> (2 + 2 * a)) & 3 != 0),
                    self.feature_mask(v),
                );
                (d, v)
            })
            .collect();
        scored.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let pending: Vec<usize> = scored.into_iter().map(|(_, v)| v).collect();
        let mut changed = false;
        let edges = self.edges_with_lengths();
        let size = self.sizes_with_lengths(o, &edges)?;
        for &v in pending.iter().take(32) {
            if self.vt[v].is_empty() || self.vt[v].len() > 4 {
                continue;
            }
            for w in self.adjacent(v) {
                if self.collapse(v, w, &size, o) {
                    stats.collapses += 1;
                    changed = true;
                    break;
                }
            }
        }
        let seeds: Vec<Vec<usize>> = pending
            .iter()
            .filter(|&&v| !self.vt[v].is_empty())
            .take(32)
            .map(|&v| vec![v])
            .collect();
        if !seeds.is_empty() {
            let mut output = crate::implicit::intersection::Output {
                mesh: Mesh {
                    points: self.points.clone(),
                    tets: self
                        .tets
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &t)| self.alive[i].then_some(t))
                        .collect(),
                    surface: Vec::new(),
                },
                parameters: self.points.clone(),
                constraints: self
                    .features
                    .iter()
                    .map(|&m| m as crate::implicit::intersection::ConstraintMask)
                    .collect(),
                quality: Default::default(),
            };
            let bounds = self.bounds;
            let cell = 0.25 * o.max_length;
            let options = crate::implicit::Options {
                bounds,
                cells: std::array::from_fn(|a| {
                    ((bounds[1][a] - bounds[0][a]) / cell).round().max(1.) as usize
                }),
                minimum_quality: self.g.minimum_quality().max(1e-6),
                max_tetrahedra: maximum,
                ..Default::default()
            };
            let moved = crate::implicit::intersection::project_neighborhoods(
                &mut output,
                &options,
                fields,
                &|p| p,
                &seeds,
                None,
            )?;
            if moved > 0 {
                let affected: Vec<_> = self
                    .points
                    .iter()
                    .zip(&output.mesh.points)
                    .enumerate()
                    .filter_map(|(v, (old, new))| (old != new).then_some(v))
                    .collect();
                self.points = output.mesh.points;
                for &v in &affected {
                    self.refresh_vertex_tets(v);
                }
                for v in affected {
                    self.refresh(v);
                }
                stats.moves += moved;
                changed = true;
            }
        }
        self.pending = pending
            .into_iter()
            .filter(|&v| {
                !self.vt[v].is_empty()
                    && self.constraint_distance(
                        self.points[v],
                        std::array::from_fn(|a| (self.masks[v] >> (2 + 2 * a)) & 3 != 0),
                        self.feature_mask(v),
                    ) > 1e-10
            })
            .collect();
        self.check_budget(maximum)?;
        Ok(changed)
    }

    fn settle(&mut self, guard: f64, maximum: usize) -> Result<bool, String> {
        let mut changed = false;
        let pending = std::mem::take(&mut self.pending);
        for v in pending {
            if self.vt[v].is_empty() {
                continue;
            }
            let mask = self.masks[v];
            let level = self.level(self.points[v]);
            // Same floor as a split: geometry may not be bought with slivers.
            let floor = (0.5 * self.worst(&self.vt[v]).min(guard))
                .max(self.g.minimum_quality())
                .max(1e-6);
            let Some(q) = self.project(self.points[v], mask, level, self.feature_mask(v)) else {
                self.pending.push(v);
                continue;
            };
            let blocking: Vec<usize> = self.vt[v]
                .iter()
                .copied()
                .filter(|&t| mmg(self.tet_points(self.tets[t], Some((v, q)))) < floor)
                .collect();
            let crossing = !self.keeps_cells(v, q);
            if blocking.is_empty() && crossing {
                self.pending.push(v);
                continue;
            }
            if blocking.is_empty() {
                changed |= self.points[v] != q;
                self.set_point(v, q);
                self.refresh(v);
                continue;
            }
            if !crossing && self.settle_with_cap_neighbor(v, q, guard) {
                changed = true;
                continue;
            }
            let origin = self.points[v];
            let residual = (self.g.value(origin) - level).abs();
            let partial = (1..=8).find_map(|halvings| {
                let fraction = 0.5f64.powi(halvings);
                let candidate =
                    std::array::from_fn(|axis| origin[axis] + fraction * (q[axis] - origin[axis]));
                if !self.g.contains(candidate) {
                    return None;
                }
                let value = self.g.value(candidate);
                (self.g.level(value, self.threshold) == level
                    && (value - level).abs() < 0.999 * residual
                    && self.keeps_cells(v, candidate)
                    && self.vt[v].iter().all(|&tetrahedron| {
                        mmg(self.tet_points(self.tets[tetrahedron], Some((v, candidate)))) >= floor
                    }))
                .then_some(candidate)
            });
            if let Some(candidate) = partial {
                changed = true;
                self.set_point(v, candidate);
                self.refresh(v);
                self.pending.push(v);
                continue;
            }
            // Make room: split the longest edge facing the vertex in each element the
            // move would flatten, then try again in the next round.
            let mut facing = Vec::new();
            for t in blocking {
                let rest: Vec<usize> = self.tets[t].into_iter().filter(|&w| w != v).collect();
                let mut best = (0., [rest[0], rest[1]]);
                for (i, j) in [(0, 1), (1, 2), (0, 2)] {
                    let l = self.length(rest[i], rest[j]);
                    if l > best.0 {
                        best = (l, [rest[i], rest[j]]);
                    }
                }
                facing.push(best.1);
            }
            for [a, b] in facing {
                if !self.shell_inline(a, b).is_empty() {
                    changed |= self.split(a, b, guard, false).is_some();
                    self.check_budget(maximum)?;
                }
            }
            self.pending.push(v);
        }
        Ok(changed)
    }

    fn enforce(&mut self, o: &Options, stats: &mut Stats, maximum: usize) -> Result<(), String> {
        let mut coupled_attempts = 0;
        let hi = self.bounds[1];
        let mut face_dist_cache: FastMap<Face, f64> = FastMap::default();
        let mut edge_dist_cache: FastMap<EdgeSampleKey, (f64, f64)> = FastMap::default();
        let mut dirty_verts: Vec<usize> = Vec::new();
        for _ in 0..16 {
            self.g.check()?;
            let settled = self.settle(o.quality_guard, maximum)?;
            if settled {
                face_dist_cache.clear();
                edge_dist_cache.clear();
                dirty_verts.clear();
            } else if !dirty_verts.is_empty() {
                let s = self.next_stamp();
                for v in dirty_verts.drain(..) {
                    self.stamp[v] = s;
                }
                let stamp = &self.stamp;
                face_dist_cache
                    .retain(|f, _| stamp[f[0]] != s && stamp[f[1]] != s && stamp[f[2]] != s);
                edge_dist_cache.retain(|(e, _), _| stamp[e[0]] != s && stamp[e[1]] != s);
            }
            let mut flagged = Vec::new();
            let mut worst = 0f64;
            if self.g.constraints().is_none() {
                let mut wall_records: Vec<(Face, [EdgeSampleKey; 3])> =
                    Vec::with_capacity(self.faces.len());
                let mut miss_pts: Vec<Point> = Vec::new();
                let mut miss_locked: Vec<[bool; 3]> = Vec::new();
                let mut miss_faces: Vec<Face> = Vec::new();
                let mut miss_edge_pts: Vec<Point> = Vec::new();
                let mut miss_edge_locked: Vec<[bool; 3]> = Vec::new();
                let mut miss_edges: Vec<(EdgeSampleKey, f64)> = Vec::new();
                let mut seen_miss_edges: FastMap<EdgeSampleKey, ()> = FastMap::default();

                // Single pass over wall faces: gather centroid and deduplicated edge cache misses.
                for (&f, &label) in &self.faces {
                    if label != 0 {
                        continue;
                    }
                    let p = self.local(f.map(|i| self.points[i]));
                    if !face_dist_cache.contains_key(&f) {
                        let c = self.wrap_sample([
                            (p[0][0] + p[1][0] + p[2][0]) / 3.,
                            (p[0][1] + p[1][1] + p[2][1]) / 3.,
                            (p[0][2] + p[1][2] + p[2][2]) / 3.,
                        ]);
                        miss_faces.push(f);
                        miss_pts.push(c);
                        miss_locked.push([false; 3]);
                    }
                    let mut keys = [([0usize; 2], 0u8); 3];
                    for (slot, (i, j)) in [(0, 1), (1, 2), (0, 2)].into_iter().enumerate() {
                        let edge = [f[i].min(f[j]), f[i].max(f[j])];
                        let m = self.wrap_sample([
                            0.5 * (p[i][0] + p[j][0]),
                            0.5 * (p[i][1] + p[j][1]),
                            0.5 * (p[i][2] + p[j][2]),
                        ]);
                        let mut hi_bits = 0u8;
                        if self.any_periodic {
                            for a in 0..3 {
                                if self.period[a].is_some() && m[a] == hi[a] {
                                    hi_bits |= 1 << a;
                                }
                            }
                        }
                        let key = (edge, hi_bits);
                        keys[slot] = key;
                        if !edge_dist_cache.contains_key(&key)
                            && seen_miss_edges.insert(key, ()).is_none()
                        {
                            miss_edges.push((key, norm(sub(p[j], p[i]))));
                            miss_edge_pts.push(m);
                            miss_edge_locked.push(self.locked(f[i], f[j]));
                        }
                    }
                    wall_records.push((f, keys));
                }
                let n_mf = miss_faces.len();
                miss_pts.extend(miss_edge_pts);
                miss_locked.extend(miss_edge_locked);
                if !miss_pts.is_empty() {
                    let distances = self.eval_batch_distances(&miss_pts, &miss_locked);
                    for (i, f) in miss_faces.into_iter().enumerate() {
                        face_dist_cache.insert(f, distances[i]);
                    }
                    for (i, (key, len)) in miss_edges.into_iter().enumerate() {
                        edge_dist_cache.insert(key, (distances[n_mf + i], len));
                    }
                }
                for (f, keys) in wall_records {
                    let dc = face_dist_cache[&f];
                    worst = worst.max(dc);
                    let mut any = false;
                    let mut longest = (0., keys[0].0);
                    for key in keys {
                        let (d, l) = edge_dist_cache[&key];
                        worst = worst.max(d);
                        if l > longest.0 {
                            longest = (l, key.0);
                        }
                        if d > o.tolerance {
                            flagged.push((d, l, key.0));
                            any = true;
                        }
                    }
                    if dc > o.tolerance && !any {
                        flagged.push((dc, longest.0, longest.1));
                    }
                }
            } else {
                let wall: Vec<Face> = self
                    .faces
                    .iter()
                    .filter(|(_, l)| **l == 0)
                    .map(|(f, _)| *f)
                    .collect();
                let mut edge_cache: FastMap<([usize; 2], u8), (f64, f64)> =
                    FastMap::with_capacity_and_hasher(wall.len() * 2, Default::default());
                for f in wall {
                    let p = self.local(f.map(|i| self.points[i]));
                    let c = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
                    let features = self.constraint_faces.as_ref().map_or(0, |faces| faces[&f]);
                    let dc = self.constraint_distance(c, [false; 3], features);
                    worst = worst.max(dc);
                    let mut any = false;
                    let mut longest = (0., [f[0], f[1]]);
                    for (i, j) in [(0, 1), (1, 2), (0, 2)] {
                        let edge = [f[i].min(f[j]), f[i].max(f[j])];
                        let m = std::array::from_fn(|a| 0.5 * (p[i][a] + p[j][a]));
                        let mut hi_bits = 0u8;
                        if self.any_periodic {
                            let mw = self.wrap_sample(m);
                            for a in 0..3 {
                                if self.period[a].is_some() && mw[a] == hi[a] {
                                    hi_bits |= 1 << a;
                                }
                            }
                        }
                        let (d, l) = *edge_cache.entry((edge, hi_bits)).or_insert_with(|| {
                            let d = self.constraint_distance(
                                m,
                                self.locked(f[i], f[j]),
                                self.feature_mask(f[i]) & self.feature_mask(f[j]),
                            );
                            let l = norm(sub(p[j], p[i]));
                            (d, l)
                        });
                        worst = worst.max(d);
                        if l > longest.0 {
                            longest = (l, edge);
                        }
                        if d > o.tolerance {
                            flagged.push((d, l, edge));
                            any = true;
                        }
                    }
                    if dc > o.tolerance && !any {
                        flagged.push((dc, longest.0, longest.1));
                    }
                }
            }
            stats.maximum_error = worst;
            if flagged.is_empty() {
                return Ok(());
            }
            // Preserve the worst report for a shared edge, then repair the largest
            // defect before another split spends its cavity's quality margin.
            flagged.sort_by(|a, b| a.2.cmp(&b.2).then_with(|| b.0.total_cmp(&a.0)));
            flagged.dedup_by_key(|e| e.2);
            flagged.sort_by(|a, b| {
                b.0.total_cmp(&a.0)
                    .then_with(|| b.1.total_cmp(&a.1))
                    .then_with(|| a.2.cmp(&b.2))
            });
            let mut progress = settled;
            let mut blocked_vertices = Vec::new();
            for (_, _, [a, b]) in flagged {
                let shell = self.shell_inline(a, b);
                if shell.is_empty() {
                    continue;
                }
                if self.length(a, b) >= o.min_length
                    && self.split(a, b, o.quality_guard, false).is_some()
                {
                    self.check_budget(maximum)?;
                    stats.error_splits += 1;
                    progress = true;
                } else if coupled_attempts < 8 && self.length(a, b) >= o.min_length && {
                    coupled_attempts += 1;
                    self.split_coupled(a, b, o, maximum, stats)?
                } {
                    stats.error_splits += 1;
                    progress = true;
                } else {
                    for &t in shell.as_slice() {
                        blocked_vertices.extend(self.tets[t]);
                    }
                }
            }
            if !blocked_vertices.is_empty() {
                // Error insertion may need room that the preceding quality pass
                // could not see before its new wall nodes existed.
                blocked_vertices.sort_unstable();
                blocked_vertices.dedup();
                for v in blocked_vertices {
                    if self.relocate(v, o) {
                        dirty_verts.push(v);
                        stats.moves += 1;
                        progress = true;
                    }
                }
            }
            if !progress {
                return Ok(());
            }
        }
        Ok(())
    }

    fn facet_error(&self, points: [Point; 3], features: u64) -> f64 {
        self.g.constraints().map_or(f64::INFINITY, |fields| {
            crate::projection::facet_distance(fields, features, points, self.g.bounds())
        })
    }

    fn retained_output(&self) -> crate::implicit::intersection::Output {
        let mut surface: Vec<_> = self.faces.keys().copied().collect();
        surface.sort_unstable();
        crate::implicit::intersection::Output {
            mesh: Mesh {
                points: self.points.clone(),
                tets: self
                    .tets
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &t)| self.alive[i].then_some(t))
                    .collect(),
                surface,
            },
            parameters: self.points.clone(),
            constraints: self
                .features
                .iter()
                .map(|&m| m as crate::implicit::intersection::ConstraintMask)
                .collect(),
            quality: Default::default(),
        }
    }

    fn fit_geometry(
        &mut self,
        o: &Options,
        maximum: usize,
        bad: &[(f64, Face)],
        tolerance: f64,
        stats: &mut Stats,
    ) -> Result<bool, String> {
        let fields = self.g.constraints().expect("retained geometry");
        let bounds = self.g.bounds();
        let cell = 0.25 * o.max_length;
        let options = crate::implicit::Options {
            bounds,
            cells: std::array::from_fn(|a| {
                ((bounds[1][a] - bounds[0][a]) / cell).round().max(1.) as usize
            }),
            minimum_quality: self.g.minimum_quality().max(1e-6),
            max_tetrahedra: maximum,
            ..Default::default()
        };
        let mut seen = std::collections::BTreeSet::new();
        let mut attempts = 0;
        for &(_, face) in bad.iter().take(8) {
            let mut seeds = face;
            seeds.sort_by_key(|&v| (self.vt[v].len(), v));
            for seed in seeds {
                if !seen.insert(seed) {
                    continue;
                }
                if attempts == 8 {
                    return Ok(false);
                }
                attempts += 1;
                let mut output = self.retained_output();
                crate::implicit::intersection::project_neighborhoods(
                    &mut output,
                    &options,
                    fields,
                    &|p| p,
                    &[vec![seed]],
                    None,
                )?;
                crate::implicit::intersection::project_neighborhoods(
                    &mut output,
                    &options,
                    fields,
                    &|p| p,
                    &[vec![seed]],
                    Some(tolerance),
                )?;
                let affected: Vec<_> = self
                    .points
                    .iter()
                    .zip(&output.mesh.points)
                    .enumerate()
                    .filter_map(|(v, (old, new))| (old != new).then_some(v))
                    .collect();
                if affected.is_empty() {
                    continue;
                }
                let mut changed = vec![false; self.points.len()];
                for &v in &affected {
                    changed[v] = true;
                }
                let valid = output.mesh.surface.iter().all(|f| {
                    if *f != face && !f.iter().any(|&v| changed[v]) {
                        return true;
                    }
                    let active = f
                        .iter()
                        .fold(u64::MAX, |mask, &v| mask & u64::from(output.constraints[v]));
                    crate::projection::facet_distance(
                        fields,
                        active,
                        f.map(|v| output.mesh.points[v]),
                        bounds,
                    ) <= tolerance
                });
                if !valid {
                    continue;
                }
                self.points = output.mesh.points;
                stats.moves += affected.len();
                for &v in &affected {
                    self.refresh_vertex_tets(v);
                }
                for v in affected {
                    self.refresh(v);
                }
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Recover failed surface chords with guarded contraction or coupled motion.
    /// Every changed boundary facet must pass the strict sampled geometry gate.
    fn recover_geometry(
        &mut self,
        o: &Options,
        maximum: usize,
        stats: &mut Stats,
    ) -> Result<(), String> {
        let tolerance = self.g.geometry_tolerance().unwrap_or(o.tolerance);
        if self.g.constraints().is_none()
            || self.period.iter().any(Option::is_some)
            || stats.maximum_error <= tolerance
        {
            return Ok(());
        }
        // Recovery may replace an overrefined local target, while retaining
        // the user's maximum length and every geometry and quality gate.
        let sizes = vec![o.max_length; self.points.len()];
        for _ in 0..8 {
            self.g.check()?;
            let mut bad: Vec<_> = self
                .faces
                .keys()
                .filter_map(|&f| {
                    let mask = self.constraint_faces.as_ref().map_or(0, |faces| faces[&f]);
                    let error = self.facet_error(f.map(|v| self.points[v]), mask);
                    (error > tolerance).then_some((error, f))
                })
                .collect();
            bad.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
            let mut changed = false;
            'faces: for &(_, f) in bad.iter().take(8) {
                for [a, b] in [[f[0], f[1]], [f[0], f[2]], [f[1], f[2]]] {
                    for (u, v) in [(a, b), (b, a)] {
                        if self.collapse_with_tolerance(u, v, &sizes, o, Some(o.tolerance)) {
                            stats.collapses += 1;
                            changed = true;
                            break 'faces;
                        }
                    }
                }
            }
            if !changed && !self.fit_geometry(o, maximum, &bad, tolerance, stats)? {
                break;
            }
            self.check_budget(maximum)?;
        }
        stats.maximum_error = self
            .faces
            .keys()
            .map(|&f| {
                let mask = self.constraint_faces.as_ref().map_or(0, |faces| faces[&f]);
                self.facet_error(f.map(|v| self.points[v]), mask)
            })
            .fold(0_f64, f64::max);
        Ok(())
    }

    /// Unfold the torus into the box: each tetrahedron moves to the cell holding its
    /// centroid, and plane vertices get one copy per side they are used on.
    fn into_mesh_with_constraints(
        self,
    ) -> Result<
        (
            Mesh,
            Option<Vec<crate::implicit::intersection::ConstraintMask>>,
        ),
        crate::error::TrialError,
    > {
        let [lo, hi] = self.bounds;
        let track_constraints = self.g.constraints().is_some();
        let mut base_map = vec![usize::MAX; self.points.len()];
        let mut shifted_map: FastMap<(usize, [u8; 3]), usize> = FastMap::default();
        let mut points = Vec::with_capacity(self.points.len());
        let mut constraints = if track_constraints {
            Vec::with_capacity(self.points.len())
        } else {
            Vec::new()
        };
        let mut tets = Vec::with_capacity(self.live_tetrahedra);
        if !self.any_periodic {
            for (t, tet) in self.tets.iter().enumerate() {
                if !self.alive[t] {
                    continue;
                }
                let mut out = [0; 4];
                for (k, &v) in tet.iter().enumerate() {
                    let mapped = base_map[v];
                    out[k] = if mapped != usize::MAX {
                        mapped
                    } else {
                        let id = points.len();
                        points.push(self.points[v]);
                        if track_constraints {
                            constraints.push(self.feature_mask(v)
                                as crate::implicit::intersection::ConstraintMask);
                        }
                        base_map[v] = id;
                        id
                    };
                }
                tets.push(out);
            }
        } else {
            for (t, tet) in self.tets.iter().enumerate() {
                if !self.alive[t] {
                    continue;
                }
                let mut p = self.tet_points(*tet, None);
                for a in 0..3 {
                    if let Some(l) = self.period[a] {
                        let c = (p[0][a] + p[1][a] + p[2][a] + p[3][a]) * 0.25;
                        if !(c >= lo[a] && c < hi[a] - 1e-12 * l) {
                            let shift = ((c - lo[a]) / l).floor() * l;
                            if shift != 0. {
                                for q in &mut p {
                                    q[a] -= shift;
                                }
                            }
                        }
                    }
                }
                let mut out = [0; 4];
                for (k, &v) in tet.iter().enumerate() {
                    let mut image = [0u8; 3];
                    let mut q = self.points[v];
                    for a in 0..3 {
                        if let Some(l) = self.period[a] {
                            let diff = p[k][a] - q[a];
                            if diff.abs() >= 0.5 * l {
                                let m = (diff / l).round();
                                if m == 1. && q[a] == lo[a] {
                                    image[a] = 1;
                                    q[a] = hi[a];
                                } else if m != 0. {
                                    return Err(crate::error::TrialError::Rejected(format!(
                                        "a tetrahedron crosses a periodic plane: tet={t}, vertex={v}, axis={a}, image={m}, canonical={q:?}, local={:?}, mask={}, tet_points={:?}",
                                        p[k],
                                        self.masks[v],
                                        tet.map(|vertex| self.points[vertex])
                                    )));
                                }
                            }
                        }
                    }
                    out[k] = if image == [0, 0, 0] {
                        let mapped = base_map[v];
                        if mapped != usize::MAX {
                            mapped
                        } else {
                            let id = points.len();
                            points.push(q);
                            if track_constraints {
                                constraints.push(self.feature_mask(v)
                                    as crate::implicit::intersection::ConstraintMask);
                            }
                            base_map[v] = id;
                            id
                        }
                    } else {
                        *shifted_map.entry((v, image)).or_insert_with(|| {
                            let id = points.len();
                            points.push(q);
                            if track_constraints {
                                constraints.push(self.feature_mask(v)
                                    as crate::implicit::intersection::ConstraintMask);
                            }
                            id
                        })
                    };
                }
                tets.push(out);
            }
        }
        let surface = crate::boundary(&tets).map_err(crate::error::TrialError::Rejected)?;
        Ok((
            Mesh {
                points,
                tets,
                surface,
            },
            track_constraints.then_some(constraints),
        ))
    }
}

/// Adapt a valid boundary-conforming mesh towards curvature and thickness sizes.
pub(crate) fn adapt(
    mesh: &mut Mesh,
    g: &impl Geometry,
    threshold: f64,
    periodic: [bool; 3],
    o: &Options,
    maximum: usize,
) -> Result<Stats, String> {
    adapt_with_polish(mesh, g, threshold, periodic, o, maximum, 0, None)
}

/// Elements below this MMG quality seed edge removals and face swaps.
const SLIVER: f64 = 0.4;
/// Elements below this MMG quality seed edge splits and collapses.
const SLIVER_EDGES: f64 = 0.2;
/// Edge lengths, in background cells, outside which a seeded edge is remeshed.
const SLIVER_SHORT: f64 = 0.3;
const SLIVER_LONG: f64 = 1.6;
/// A collapse may lower the worst incident quality to this fraction; the
/// swaps and the relocation that follow recover from the shorter edge.
const SLIVER_KEEP: f64 = 0.3;
/// Defeaturing folds wall vertices within this many cells of a box-edge
/// crossing onto it.
const SLIVER_REACH: f64 = 0.5;

#[derive(Clone, Copy)]
pub(crate) struct Defeaturing {
    pub reach: f64,
    /// Keep each cap slide within `reach` of the vertex at the start of the search.
    pub bound_cap_travel: bool,
}

/// Local remeshing around poor elements with MMG's operators: collapse short
/// edges, halve overlong ones, then remove interior edges and swap interior
/// faces.
///
/// Periodic images are one vertex here, so every operation keeps opposite
/// caps identical. `h` is the background cell size and `tolerance` bounds
/// the wall deviation a collapse may add.
///
/// `defeature`, a wall deviation bound of its own, also moves the crossings
/// of the wall with a box edge: two crossings of one edge merge, removing the
/// tongue between them, and a crossing next to a box corner slides along its
/// edge. A wall grazing a box edge or corner leaves an angle no conforming
/// element can fill, so both alter the geometry. Returns the operation count
/// and the number of such moves.
pub(crate) fn remove_slivers(
    mesh: &mut Mesh,
    g: &impl Geometry,
    threshold: f64,
    periodic: [bool; 3],
    h: f64,
    tolerance: f64,
    defeature: Option<Defeaturing>,
) -> Result<(usize, usize), crate::error::TrialError> {
    let mut s = Tets::new(mesh, g, threshold, periodic);
    let mut total = 0;
    let mut merged = 0;
    for _ in 0..4 {
        g.check()?;
        let mut changed = 0;
        let seeded = |s: &Tets<_>, limit: f64| -> Vec<(f64, [usize; 2])> {
            let mut edges = Vec::new();
            for t in 0..s.tets.len() {
                if s.alive[t] && s.tet_mmg[t] < limit {
                    let tet = s.tets[t];
                    for i in 0..4 {
                        for j in i + 1..4 {
                            let edge = [tet[i].min(tet[j]), tet[i].max(tet[j])];
                            edges.push((s.length(edge[0], edge[1]), edge));
                        }
                    }
                }
            }
            edges.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            edges.dedup();
            edges
        };
        // No sizing limit on what a collapse may lengthen.
        let unbounded = vec![f64::INFINITY; s.points.len()];
        for (length, [u, v]) in seeded(&s, SLIVER_EDGES) {
            if length >= SLIVER_SHORT * h {
                break;
            }
            for (u, v) in [(u, v), (v, u)] {
                if s.vt[u].is_empty() || s.vt[v].is_empty() {
                    break;
                }
                if s.folds_into_plane(u, v) {
                    continue;
                }
                let o = Options {
                    tolerance,
                    quality_guard: (SLIVER_KEEP * s.worst(&s.vt[u])).clamp(1e-3, 0.99),
                    ..Options::default()
                };
                if s.collapse(u, v, &unbounded, &o) {
                    changed += 1;
                    break;
                }
            }
        }
        if let Some(envelope) = defeature {
            let tolerance = envelope.reach;
            s.merge_corners = true;
            let o = Options {
                tolerance,
                quality_guard: 1e-3,
                ..Options::default()
            };
            // Empty the tongue first: fold the wall vertices next to a
            // crossing onto it.
            for (length, [u, v]) in seeded(&s, SLIVER_EDGES) {
                if length >= SLIVER_REACH * h {
                    break;
                }
                for (u, v) in [(u, v), (v, u)] {
                    let (mu, mv) = (s.masks[u], s.masks[v]);
                    if s.vt[u].is_empty()
                        || s.vt[v].is_empty()
                        || mv & WALL == 0
                        || mv.count_ones() < 3
                        || mu & WALL == 0
                        || mu == mv
                        || mu & !mv != 0
                        || s.folds_into_plane(u, v)
                    {
                        continue;
                    }
                    if s.collapse(u, v, &unbounded, &o) {
                        changed += 1;
                        break;
                    }
                }
            }
            for (_, [u, v]) in seeded(&s, SLIVER_EDGES) {
                if s.vt[u].is_empty()
                    || s.vt[v].is_empty()
                    || s.masks[u] != s.masks[v]
                    || s.masks[u] & WALL == 0
                    || s.masks[u].count_ones() < 3
                {
                    continue;
                }
                // Meet part of the way: moving one crossing the whole length
                // inverts its star.
                let done = [(u, v), (v, u)].into_iter().any(|(u, v)| {
                    let (pu, pv) = (s.points[u], s.points[v]);
                    let d = s.delta(pv, pu);
                    let shell = s.shell(u, v);
                    let kept: Vec<usize> = s.vt[v]
                        .iter()
                        .copied()
                        .filter(|t| !shell.contains(t))
                        .collect();
                    let done = [0.5, 0.25, 0.75, 0.].into_iter().any(|along| {
                        let moved = s.wrap(std::array::from_fn(|a| pv[a] + along * d[a]));
                        s.set_point(v, moved);
                        s.worst(&kept) > o.quality_guard
                            && !s.folds_into_plane(u, v)
                            && s.collapse(u, v, &unbounded, &o)
                    });
                    if !done {
                        s.set_point(v, pv);
                    }
                    done
                });
                if done {
                    changed += 1;
                    merged += 1;
                }
            }
            s.merge_corners = false;
            let [lo, hi] = s.bounds;
            // A crossing next to a box corner cannot be merged away: slide
            // it along its box edge, staying within the tolerance of the wall.
            let mut crossings: Vec<usize> = (0..s.tets.len())
                .filter(|&t| s.alive[t] && s.tet_mmg[t] < SLIVER_EDGES)
                .flat_map(|t| s.tets[t])
                .filter(|&v| s.masks[v] & WALL != 0 && s.masks[v].count_ones() == 3)
                .collect();
            crossings.sort_unstable();
            crossings.dedup();
            for v in crossings {
                let free: Vec<usize> = (0..3)
                    .filter(|a| (s.masks[v] >> (2 + 2 * a)) & 3 == 0)
                    .collect();
                let [axis] = free[..] else { continue };
                let start = s.points[v];
                let star = s.vt[v].clone();
                let mut best = (s.worst(&star), start);
                for step in -8..=8 {
                    let mut p = start;
                    p[axis] += tolerance * f64::from(step) / 8.;
                    // Stay between the two corners of the box edge.
                    if p[axis] <= lo[axis] || p[axis] >= hi[axis] {
                        continue;
                    }
                    s.set_point(v, p);
                    let fits = s.near_wall(v, tolerance)?;
                    let q = s.worst(&star);
                    if fits && q > 1.05 * best.0 {
                        best = (q, s.points[v]);
                    }
                }
                s.set_point(v, best.1);
                if best.1 != start {
                    s.refresh(v);
                    changed += 1;
                    merged += 1;
                }
            }
            // Envelope: any other wall vertex of a poor element may
            // leave the wall by up to the tolerance, inside its box planes.
            let mut loose: Vec<usize> = (0..s.tets.len())
                .filter(|&t| s.alive[t] && s.tet_mmg[t] < SLIVER_EDGES)
                .flat_map(|t| s.tets[t])
                .filter(|&v| s.masks[v] & WALL != 0 && s.masks[v].count_ones() < 3)
                .collect();
            loose.sort_unstable();
            loose.dedup();
            for v in loose {
                let start = s.points[v];
                let star = s.vt[v].clone();
                let mut best = (s.worst(&star), start);
                let mut step = 0.5 * tolerance;
                let bound_travel = envelope.bound_cap_travel && s.masks[v] & !WALL != 0;
                let mask_v = s.masks[v];
                for _ in 0..4 {
                    let centre = best.1;
                    for axis in (0..3).filter(|a| (mask_v >> (2 + 2 * a)) & 3 == 0) {
                        for sign in [-1., 1.] {
                            let mut p = centre;
                            p[axis] += sign * step;
                            // Crossing a box plane would change the caps.
                            if p[axis] <= lo[axis]
                                || p[axis] >= hi[axis]
                                || (bound_travel && norm(sub(p, start)) > tolerance)
                            {
                                continue;
                            }
                            s.set_point(v, p);
                            let q = s.worst(&star);
                            if q > 1.05 * best.0 && s.near_wall(v, tolerance)? {
                                best = (q, s.points[v]);
                            }
                        }
                    }
                    if best.1 == centre {
                        step *= 0.5;
                    }
                }
                s.set_point(v, best.1);
                if best.1 != start {
                    s.refresh(v);
                    changed += 1;
                    merged += 1;
                }
            }
        }
        // Off the wall the midpoint needs no projection.
        for &(length, [u, v]) in seeded(&s, SLIVER_EDGES).iter().rev() {
            if length <= SLIVER_LONG * h {
                break;
            }
            if !s.shell_inline(u, v).is_empty()
                && s.edge_faces_inline(u, v).1 & WALL == 0
                && s.split(u, v, 0.3, false).is_some()
            {
                changed += 1;
            }
        }
        for (_, [u, v]) in seeded(&s, SLIVER) {
            if s.remove_edge(u, v) || s.swap_boundary_edge(u, v, tolerance)? {
                changed += 1;
            }
        }
        for t in 0..s.tets.len() {
            if !s.alive[t] || s.tet_mmg[t] >= SLIVER {
                continue;
            }
            for i in 0..4 {
                if s.alive[t] && s.swap_face(t, i) {
                    changed += 1;
                    break;
                }
            }
        }
        if changed == 0 {
            break;
        }
        total += changed;
    }
    if total > 0 {
        *mesh = s.into_mesh_with_constraints()?.0;
    }
    Ok((total, merged))
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn adapt_with_polish(
    mesh: &mut Mesh,
    g: &impl Geometry,
    threshold: f64,
    periodic: [bool; 3],
    o: &Options,
    maximum: usize,
    polish: usize,
    constraints: Option<&[crate::implicit::intersection::ConstraintMask]>,
) -> Result<Stats, String> {
    adapt_with_constraints(
        mesh,
        g,
        threshold,
        periodic,
        o,
        maximum,
        polish,
        constraints,
    )
    .map(|(stats, _)| stats)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn adapt_with_constraints(
    mesh: &mut Mesh,
    g: &impl Geometry,
    threshold: f64,
    periodic: [bool; 3],
    o: &Options,
    maximum: usize,
    polish: usize,
    constraints: Option<&[crate::implicit::intersection::ConstraintMask]>,
) -> Result<
    (
        Stats,
        Option<Vec<crate::implicit::intersection::ConstraintMask>>,
    ),
    String,
> {
    if !(o.tolerance > 0. && o.min_length > 0. && o.max_length >= o.min_length)
        || o.gradation.is_nan()
        || o.gradation <= 0.
        || !(0.0..1.).contains(&o.quality_guard)
        || o.layers.is_nan()
        || o.layers < 0.
        || o.iterations > 100
    {
        return Err("invalid adaptation options".into());
    }
    let [lo, hi] = g.bounds();
    if (0..3).any(|a| periodic[a] && o.max_length > 0.25 * (hi[a] - lo[a])) {
        return Err("periodic adaptation needs max_length <= a quarter of the period".into());
    }
    if constraints
        .is_some_and(|masks| masks.len() != mesh.points.len() || periodic.iter().any(|&a| a))
    {
        return Err("retained constraints require one mask per nonperiodic vertex".into());
    }
    let mut s = if constraints.is_some() {
        Tets::with_constraints(mesh, g, threshold, periodic, constraints)
    } else {
        Tets::new(mesh, g, threshold, periodic)
    };
    s.check_budget(maximum)?;
    let mut stats = Stats::default();
    let mut clock = std::time::Instant::now();
    let mut lap = |stats: &mut Stats, phase: usize| {
        stats.seconds[phase] += clock.elapsed().as_secs_f64();
        clock = std::time::Instant::now();
    };
    for _ in 0..o.iterations {
        g.check()?;
        let edges = s.edges_with_lengths();
        let size = s.sizes_with_lengths(o, &edges)?;
        lap(&mut stats, 0);
        let mut long: Vec<(f64, [usize; 2])> = edges
            .iter()
            .filter_map(|&([u, v], l)| {
                let r = l / (0.5 * (size[u] + size[v]));
                (r > SPLIT).then_some((r, [u, v]))
            })
            .collect();
        long.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut reclaimed_budget = false;
        let mut splits_in_iter = 0usize;
        for (_, [u, v]) in long {
            if !reclaimed_budget
                && s.live_tetrahedra.saturating_add(s.shell_inline(u, v).len()) > maximum
            {
                // A split adds one cell per incident tet. Reclaim overresolved
                // cells before failing the cap, using the normal size, link,
                // feature, geometry and quality guards. Try once per pass.
                lap(&mut stats, 1);
                let edges = s.edges_with_lengths();
                let size = s.sizes_with_lengths(o, &edges)?;
                lap(&mut stats, 0);
                stats.collapses += s.coarsen_with_lengths(&edges, &size, o);
                lap(&mut stats, 2);
                reclaimed_budget = true;
            }
            if s.split(u, v, o.quality_guard, true).is_some() {
                s.check_budget(maximum)?;
                stats.splits += 1;
                splits_in_iter += 1;
            }
        }
        lap(&mut stats, 1);
        let (edges, size) = if splits_in_iter > 0 || reclaimed_budget {
            let e = s.edges_with_lengths();
            let sz = s.sizes_with_lengths(o, &e)?;
            lap(&mut stats, 0);
            (e, sz)
        } else {
            (edges, size)
        };
        stats.collapses += s.coarsen_with_lengths(&edges, &size, o);
        lap(&mut stats, 2);
        // Edge removal only pays off around poor elements.
        let mut candidates = Vec::new();
        for t in 0..s.tets.len() {
            if s.alive[t] && s.tet_mmg[t] < 0.4 {
                let tet = s.tets[t];
                for i in 0..4 {
                    for j in i + 1..4 {
                        candidates.push([tet[i].min(tet[j]), tet[i].max(tet[j])]);
                    }
                }
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        for [u, v] in candidates {
            if s.remove_edge(u, v) {
                s.check_budget(maximum)?;
                stats.swaps += 1;
            }
        }
        lap(&mut stats, 3);
        for t in 0..s.tets.len() {
            if !s.alive[t] || s.tet_mmg[t] > 0.5 {
                continue;
            }
            for i in 0..4 {
                if s.alive[t] && s.swap_face(t, i) {
                    s.check_budget(maximum)?;
                    stats.swaps += 1;
                    break;
                }
            }
        }
        lap(&mut stats, 4);
        s.settle(o.quality_guard, maximum)?;
        for v in 0..s.points.len() {
            if s.relocate(v, o) {
                stats.moves += 1;
            }
        }
        lap(&mut stats, 5);
    }
    s.enforce(o, &mut stats, maximum)?;
    s.settle(o.quality_guard, maximum)?;
    if s.recover_pending(o, maximum, &mut stats)? {
        s.enforce(o, &mut stats, maximum)?;
        s.settle(o.quality_guard, maximum)?;
    }
    lap(&mut stats, 6);
    for _ in 0..polish {
        g.check()?;
        for v in 0..s.points.len() {
            if s.relocate(v, o) {
                stats.moves += 1;
            }
        }
    }
    lap(&mut stats, 5);
    s.recover_geometry(o, maximum, &mut stats)?;
    let (result, constraints) = s.into_mesh_with_constraints()?;
    *mesh = result;
    lap(&mut stats, 6);
    Ok((stats, constraints))
}

#[cfg(test)]
mod tests {
    use crate::implicit::{Options, Region, generate};
    use crate::{Point, dot};

    #[test]
    fn unfolding_rejects_a_tet_that_straddles_the_periodic_plane() {
        let mesh = crate::Mesh {
            points: vec![
                [0.98, 0.2, 0.2],
                [0.02, 0.2, 0.2],
                [0.98, 0.3, 0.2],
                [0.98, 0.2, 0.3],
            ],
            tets: vec![[0, 1, 2, 3]],
            surface: crate::boundary(&[[0, 1, 2, 3]]).unwrap(),
        };
        let state = super::Tets::new(&mesh, &crate::geometry::Legacy, 0., [true, false, false]);
        assert!(matches!(
            state.into_mesh_with_constraints(),
            Err(crate::error::TrialError::Rejected(_))
        ));
    }

    #[test]
    fn retained_distance_uses_assigned_surface_and_rejects_clip_violations() {
        use crate::geometry::Geometry;
        use crate::implicit::ScalarField;
        struct Circle(f64);
        impl ScalarField for Circle {
            fn value(&self, p: Point) -> f64 {
                self.0 * (p[0].hypot(p[1]) - 1.)
            }
            fn gradient(&self, p: Point) -> Option<Point> {
                let r = p[0].hypot(p[1]);
                Some([self.0 * p[0] / r, self.0 * p[1] / r, 0.])
            }
        }
        struct Cap;
        impl ScalarField for Cap {
            fn value(&self, p: Point) -> f64 {
                -p[2]
            }
            fn gradient(&self, _: Point) -> Option<Point> {
                Some([0., 0., -1.])
            }
        }
        struct Intersection<'a> {
            fields: [&'a dyn ScalarField; 2],
        }
        impl Geometry for Intersection<'_> {
            fn value(&self, p: Point) -> f64 {
                self.fields
                    .iter()
                    .map(|f| f.value(p))
                    .fold(f64::NEG_INFINITY, f64::max)
            }
            fn gradient(&self, p: Point) -> Point {
                let f = if self.fields[0].value(p) >= self.fields[1].value(p) {
                    self.fields[0]
                } else {
                    self.fields[1]
                };
                f.gradient(p).unwrap()
            }
            fn constraints(&self) -> Option<&[&dyn ScalarField]> {
                Some(&self.fields)
            }
            fn bounds(&self) -> [Point; 2] {
                [[-2., -2., -1.], [2., 2., 1.]]
            }
            fn rank(&self, _: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
        }
        for scale in [1e-12, 1., 1e12] {
            let circle = Circle(scale);
            let cap = Cap;
            let g = Intersection {
                fields: [&circle, &cap],
            };
            let mesh = crate::Mesh {
                points: Vec::new(),
                tets: Vec::new(),
                surface: Vec::new(),
            };
            let state = super::Tets::new(&mesh, &g, 0., [false; 3]);
            let d = state.constraint_distance([0.999, 0., 0.005], [false; 3], 1);
            assert!(
                (d - 0.001).abs() < 1e-11,
                "assigned circle error {d} at scale {scale}"
            );
            assert!(state.constraint_distance([1.003, 0., 0.005], [false; 3], 1) > 0.002);
            assert!(state.constraint_distance([0.999, 0., -0.004], [false; 3], 1) > 0.002);
        }
    }

    #[test]
    fn pending_wall_projection_repairs_periodic_cap_star_without_splitting() {
        use crate::geometry::Geometry;
        #[derive(serde::Deserialize)]
        struct FrdStar {
            points: Vec<Point>,
            tets: Vec<[usize; 4]>,
            surface: Vec<[usize; 3]>,
            wall_vertices: [usize; 2],
            offset: f64,
        }
        impl Geometry for FrdStar {
            fn value(&self, p: Point) -> f64 {
                let a = p.map(|x| x * std::f64::consts::TAU);
                let c = a.map(f64::cos);
                let d = a.map(|x| (2. * x).cos());
                self.offset / 2. - 4. * c[0] * c[1] * c[2] + d[0] * d[1] + d[1] * d[2] + d[2] * d[0]
            }
            fn gradient(&self, p: Point) -> Point {
                let a = p.map(|x| x * std::f64::consts::TAU);
                std::array::from_fn(|i| {
                    let j = (i + 1) % 3;
                    let k = (i + 2) % 3;
                    std::f64::consts::TAU
                        * (4. * a[i].sin() * a[j].cos() * a[k].cos()
                            - 2. * (2. * a[i]).sin() * ((2. * a[j]).cos() + (2. * a[k]).cos()))
                })
            }
            fn bounds(&self) -> [Point; 2] {
                [[-0.5; 3], [0.5; 3]]
            }
            fn rank(&self, p: Point) -> [i64; 3] {
                p.map(|x| (x * 1e11).round() as i64)
            }
            fn band(&self) -> bool {
                false
            }
            fn minimum_quality(&self) -> f64 {
                0.1
            }
        }
        let fixture: FrdStar =
            serde_json::from_str(include_str!("testdata/frd-cap-star.json")).unwrap();
        let mesh = crate::Mesh {
            points: fixture.points.clone(),
            tets: fixture.tets.clone(),
            surface: fixture.surface.clone(),
        };
        let mut state = super::Tets::new(&mesh, &fixture, 0., [true; 3]);
        let mut wall = fixture.points[fixture.wall_vertices[0]];
        wall[1] = -0.5;
        let v = state.points.iter().position(|&p| p == wall).unwrap();
        let target = state.project(wall, state.masks[v], 0., 0).unwrap();
        assert!(
            state.vt[v]
                .iter()
                .any(|&t| super::mmg(state.tet_points(state.tets[t], Some((v, target)))) < 0.1)
        );
        let original = state.points.clone();
        let original_tets = state.tets.clone();
        // Isolate this coupled repair from other unfinished wall projections
        // that state construction now discovers in the fixture.
        state.pending.clear();
        state.pending.push(v);
        state.settle(0.3, mesh.tets.len()).unwrap();
        assert!(
            state.pending.is_empty(),
            "the coupled move must complete the projection"
        );
        assert!(fixture.value(state.points[v]).abs() < 1e-10);
        assert_eq!(
            state.tets, original_tets,
            "repair must not add or reconnect elements"
        );
        assert_eq!(state.points.len(), original.len());
        let moved: Vec<usize> = (0..original.len())
            .filter(|&i| original[i] != state.points[i])
            .collect();
        assert_eq!(moved.len(), 2, "only the wall and cap vertex classes move");
        for i in moved {
            assert_eq!(
                original[i][1], state.points[i][1],
                "cap coordinate is exact"
            );
            if i != v {
                assert!(fixture.value(state.points[i]) <= 0.);
            }
        }
        assert!(state.worst(&(0..state.tets.len()).collect::<Vec<_>>()) >= 0.1);
    }

    #[derive(serde::Deserialize)]
    struct CapStar {
        points: Vec<Point>,
        tets: Vec<[usize; 4]>,
        surface: Vec<[usize; 3]>,
        bad_coordinates: [Point; 2],
        coefficients: Vec<[f64; 5]>,
        threshold: f64,
    }

    impl crate::geometry::Geometry for CapStar {
        fn value(&self, p: Point) -> f64 {
            self.coefficients
                .iter()
                .fold(self.threshold, |value, &[a, b, c, amplitude, phase]| {
                    value
                        - amplitude
                            * (std::f64::consts::TAU
                                * (a * (p[0] + 0.5) + b * (p[1] + 0.5) + c * (p[2] + 0.5))
                                + phase)
                                .cos()
                })
        }
        fn gradient(&self, p: Point) -> Point {
            self.coefficients
                .iter()
                .fold([0.; 3], |mut gradient, &[a, b, c, amplitude, phase]| {
                    let factor = amplitude
                        * std::f64::consts::TAU
                        * (std::f64::consts::TAU
                            * (a * (p[0] + 0.5) + b * (p[1] + 0.5) + c * (p[2] + 0.5))
                            + phase)
                            .sin();
                    for (value, mode) in gradient.iter_mut().zip([a, b, c]) {
                        *value += factor * mode;
                    }
                    gradient
                })
        }
        fn bounds(&self) -> [Point; 2] {
            [[-0.5; 3], [0.5; 3]]
        }
        fn rank(&self, p: Point) -> [i64; 3] {
            p.map(|x| (x * 1e11).round() as i64)
        }
        fn band(&self) -> bool {
            false
        }
        fn minimum_quality(&self) -> f64 {
            0.1
        }
        fn geometry_tolerance(&self) -> Option<f64> {
            Some(0.002)
        }
    }

    #[test]
    fn periodic_cap_curve_split_and_enforcement() {
        use crate::geometry::Geometry;
        let fixture: CapStar =
            serde_json::from_str(include_str!("testdata/spinodoid-cap-star.json")).unwrap();
        let mesh = crate::Mesh {
            points: fixture.points.clone(),
            tets: fixture.tets.clone(),
            surface: fixture.surface.clone(),
        };
        let mut state = super::Tets::new(&mesh, &fixture, 0., [true; 3]);
        let [u, v] = fixture
            .bad_coordinates
            .map(|point| state.points.iter().position(|p| *p == point).unwrap());
        let mid = std::array::from_fn(|a| 0.5 * (state.points[u][a] + state.points[v][a]));
        let faces = state.edge_faces(u, v);
        let mask = state.edge_mask(&faces);
        let target = state.project(mid, mask, 0., 0);
        assert_eq!(state.shell(u, v).len(), 3);
        assert!(state.distance(mid, [true, false, false]) > 0.002);
        assert!(target.is_some(), "the exact cap trace has a nearby root");
        assert!(fixture.value(target.unwrap()).abs() < 1e-10);
        let inserted = state.split(u, v, 0.3, false);
        assert!(
            inserted.is_some(),
            "a quarter projection keeps every child above quality 0.1"
        );
        let options = super::Options {
            tolerance: 0.001,
            min_length: 0.002,
            max_length: 0.1,
            ..Default::default()
        };
        let mut stats = super::Stats::default();
        state.enforce(&options, &mut stats, 5000).unwrap();
        assert!(
            stats.maximum_error <= fixture.geometry_tolerance().unwrap(),
            "periodic cap curve must pass the fixed geometry gate with its internal aim unchanged"
        );
        assert!(state.pending.is_empty());
        assert!(
            state
                .tets
                .iter()
                .enumerate()
                .filter(|(t, _)| state.alive[*t])
                .all(|(_, &tet)| super::mmg(state.tet_points(tet, None)) >= 0.1)
        );
        let mut rebuilt = super::Tets::new(&mesh, &fixture, 0., [true; 3]);
        let mut rebuilt_stats = super::Stats::default();
        rebuilt.enforce(&options, &mut rebuilt_stats, 5000).unwrap();
        assert!(
            rebuilt_stats.maximum_error <= fixture.geometry_tolerance().unwrap(),
            "the post-quality star must repair without a manually inserted midpoint"
        );
        assert!(rebuilt.pending.is_empty());
        assert!(
            rebuilt
                .tets
                .iter()
                .enumerate()
                .filter(|(t, _)| rebuilt.alive[*t])
                .all(|(_, &tet)| super::mmg(rebuilt.tet_points(tet, None)) >= 0.1)
        );
    }

    #[test]
    fn rebuilt_adaptation_resumes_partial_wall_projection() {
        use crate::geometry::Geometry;
        let fixture: CapStar =
            serde_json::from_str(include_str!("testdata/spinodoid-cap-star.json")).unwrap();
        let mesh = crate::Mesh {
            points: fixture.points.clone(),
            tets: fixture.tets.clone(),
            surface: fixture.surface.clone(),
        };
        let mut state = super::Tets::new(&mesh, &fixture, 0., [true; 3]);
        let [u, v] = fixture
            .bad_coordinates
            .map(|point| state.points.iter().position(|p| *p == point).unwrap());
        let inserted = state.split(u, v, 0.3, false).unwrap();
        let partial = state.points[inserted];
        let initial_error = fixture.value(partial).abs();
        assert!(initial_error > 1e-6 && !state.pending.is_empty());
        // Geometry closing reconstructs adjacency after the optimizer. The
        // borrowed mesh carries coordinates and facets, not the pending queue.
        let restart = crate::Mesh {
            points: state.points.clone(),
            tets: state
                .tets
                .iter()
                .enumerate()
                .filter_map(|(i, &tet)| state.alive[i].then_some(tet))
                .collect(),
            surface: state.faces.keys().copied().collect(),
        };
        let mut rebuilt = super::Tets::new(&restart, &fixture, 0., [true; 3]);
        let vertex = rebuilt.points.iter().position(|&p| p == partial).unwrap();
        for _ in 0..16 {
            if !rebuilt.settle(0.3, 5000).unwrap() {
                break;
            }
        }
        assert!(
            fixture.value(rebuilt.points[vertex]).abs() < initial_error * 0.01,
            "geometry closing must resume the partial projection after rebuilding its state"
        );
        assert_eq!(
            rebuilt.points[vertex][0], partial[0],
            "cap plane stays exact"
        );
        assert!(
            rebuilt
                .tets
                .iter()
                .enumerate()
                .filter(|(i, _)| rebuilt.alive[*i])
                .all(|(_, &tet)| super::mmg(rebuilt.tet_points(tet, None)) >= 0.1)
        );
    }

    #[test]
    fn periodic_spinodoid_closes_geometry_after_quality() {
        struct Field<'a>(&'a CapStar);
        impl crate::implicit::ScalarField for Field<'_> {
            fn value(&self, p: Point) -> f64 {
                crate::geometry::Geometry::value(self.0, p)
            }
            fn gradient(&self, p: Point) -> Option<Point> {
                Some(crate::geometry::Geometry::gradient(self.0, p))
            }
        }
        let fixture: CapStar =
            serde_json::from_str(include_str!("testdata/spinodoid-cap-star.json")).unwrap();
        let output = generate(
            &Field(&fixture),
            Options {
                bounds: [[-0.5; 3], [0.5; 3]],
                cells: [24; 3],
                periodic: [true; 3],
                geometry_tolerance: 0.002,
                minimum_quality: 0.1,
                max_tetrahedra: 250_000,
                optimize_passes: 1,
                adapt: Some(super::Options {
                    tolerance: 0.001,
                    min_length: 0.002,
                    max_length: 0.1,
                    ..Default::default()
                }),
                ..Default::default()
            },
        )
        .unwrap();
        assert!(output.diagnostics.maximum_sampled_surface_error <= 0.002);
        assert!(output.diagnostics.minimum_mmg_quality >= 0.1);
        assert!(output.mesh.points.len() <= 250_000 && output.mesh.tets.len() <= 250_000);
        assert!(output.periodic_pairs.iter().all(|pairs| !pairs.is_empty()));
    }

    struct PlaneWave;

    #[test]
    fn cap_curve_edge_error_respects_the_held_plane() {
        struct ShallowWall;
        impl crate::geometry::Geometry for ShallowWall {
            fn value(&self, p: Point) -> f64 {
                (std::f64::consts::TAU * (p[0] + 0.5)).sin() + 0.01 * (p[2] - 10. * p[1] * p[1])
            }
            fn gradient(&self, p: Point) -> Point {
                [
                    std::f64::consts::TAU * (std::f64::consts::TAU * (p[0] + 0.5)).cos(),
                    -0.2 * p[1],
                    0.01,
                ]
            }
            fn bounds(&self) -> [Point; 2] {
                [[-0.5; 3], [0.5; 3]]
            }
            fn rank(&self, _: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
        }
        let mesh = crate::Mesh {
            points: Vec::new(),
            tets: Vec::new(),
            surface: Vec::new(),
        };
        let state = super::Tets::new(&mesh, &ShallowWall, 0., [true, false, false]);
        for x in [-0.5, 0.5] {
            let p = [x, -0.025, 0.00625];
            let q = [x, 0.025, 0.00625];
            let (n, m) = (state.outward(p), state.outward(q));
            assert!(
                state.sag(p, n, q, m) < 0.0001,
                "3D normal turning understates the held-plane chord"
            );
            assert!(
                state.edge_error(p, n, q, m, 0) > 0.006,
                "cap-curve geometry guards must measure error inside the cap plane"
            );
        }
    }

    impl crate::geometry::Geometry for PlaneWave {
        fn value(&self, point: Point) -> f64 {
            (std::f64::consts::TAU * (point[1] + 0.5)).sin() + 0.001
        }
        fn gradient(&self, point: Point) -> Point {
            [
                0.,
                std::f64::consts::TAU * (std::f64::consts::TAU * (point[1] + 0.5)).cos(),
                0.,
            ]
        }
        fn bounds(&self) -> [Point; 2] {
            [[-0.5; 3], [0.5; 3]]
        }
        fn rank(&self, _point: Point) -> [i64; 3] {
            [0; 3]
        }
        fn band(&self) -> bool {
            false
        }
    }

    #[test]
    fn nonlinear_curve_mobility_counts_box_constraints() {
        struct Column<'a> {
            fields: [&'a dyn crate::implicit::ScalarField; 2],
        }
        impl crate::geometry::Geometry for Column<'_> {
            fn value(&self, p: Point) -> f64 {
                self.fields[0].value(p).max(self.fields[1].value(p))
            }
            fn gradient(&self, p: Point) -> Point {
                std::array::from_fn(|a| {
                    let mut lo = p;
                    let mut hi = p;
                    lo[a] -= 1e-6;
                    hi[a] += 1e-6;
                    (self.value(hi) - self.value(lo)) / 2e-6
                })
            }
            fn bounds(&self) -> [Point; 2] {
                [[-0.5; 3], [0.5; 3]]
            }
            fn rank(&self, _: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
            fn constraints(&self) -> Option<&[&dyn crate::implicit::ScalarField]> {
                Some(&self.fields)
            }
        }
        for scale in [1., 1e-12, 1e12] {
            let cylinder = |p: Point| scale * (p[0] * p[0] + p[1] * p[1] - 0.08);
            let plane = |p: Point| (p[1] - 0.2) / scale;
            let column = Column {
                fields: [&cylinder, &plane],
            };
            let mesh = crate::Mesh {
                points: vec![
                    [0.2, 0.2, 0.],
                    [0.2, 0.2, 0.5],
                    [0.08f64.sqrt(), 0., 0.5],
                    [0., 0.2, 0.5],
                ],
                tets: Vec::new(),
                surface: vec![[0, 1, 2], [0, 1, 3], [1, 2, 3]],
            };
            let state =
                super::Tets::with_constraints(&mesh, &column, 0., [false; 3], Some(&[3, 3, 1, 2]));
            assert!(
                !state.frozen[0],
                "two nonlinear surfaces leave a movable curve"
            );
            assert!(
                state.frozen[1],
                "an independent cap fixes the curve endpoint"
            );
            assert!(!state.frozen[2] && !state.frozen[3]);
            let moved = state
                .project([0.21, 0.21, 0.1], state.masks[0], 0., state.features[0])
                .unwrap();
            for (a, b) in moved.into_iter().zip([0.2, 0.2, 0.1]) {
                assert!((a - b).abs() < 1e-10);
            }
            let held = state
                .project([0.21, 0.21, 0.1], state.masks[1], 0., state.features[1])
                .unwrap();
            for (a, b) in held.into_iter().zip([0.2, 0.2, 0.5]) {
                assert!((a - b).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn affine_curve_mobility_counts_independent_constraints() {
        struct Column;
        impl crate::geometry::Geometry for Column {
            fn value(&self, p: Point) -> f64 {
                p[0].abs().max(p[1].abs()) - 0.2
            }
            fn gradient(&self, _: Point) -> Point {
                [1., 0., 0.]
            }
            fn bounds(&self) -> [Point; 2] {
                [[-0.5; 3], [0.5; 3]]
            }
            fn rank(&self, _: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
            fn halfspaces(&self) -> Option<&[[f64; 4]]> {
                Some(&[
                    [1., 0., 0., -0.2],
                    [-1., 0., 0., -0.2],
                    [0., 1., 0., -0.2],
                    [0., -1., 0., -0.2],
                ])
            }
        }
        let mesh = crate::Mesh {
            points: vec![
                [0.2, 0.2, 0.],
                [0.2, 0.2, 0.5],
                [0.2, 0., 0.5],
                [0., 0.2, 0.5],
            ],
            tets: Vec::new(),
            surface: vec![[0, 1, 2], [0, 1, 3], [1, 2, 3]],
        };
        let tets = super::Tets::new(&mesh, &Column, 0., [false; 3]);
        assert!(!tets.frozen[0], "two planes leave a movable line");
        assert!(tets.frozen[1], "the cap fixes the line endpoint");
        assert!(!tets.frozen[2] && !tets.frozen[3]);
        let moved = tets
            .project([0.21, 0.21, 0.1], tets.masks[0], 0., tets.features[0])
            .unwrap();
        assert_eq!(moved, [0.2, 0.2, 0.1]);
        let held = tets
            .project([0.21, 0.21, 0.1], tets.masks[1], 0., tets.features[1])
            .unwrap();
        assert_eq!(held, [0.2, 0.2, 0.5]);
    }

    #[test]
    fn periodic_distance_uses_the_correct_image_of_a_normal_jump() {
        struct C0Wall;
        impl crate::geometry::Geometry for C0Wall {
            fn value(&self, p: Point) -> f64 {
                p[0] + 0.3 * p[2].abs() - 0.35
            }
            fn gradient(&self, p: Point) -> Point {
                [1., 0., if p[2] < 0. { -0.3 } else { 0.3 }]
            }
            fn bounds(&self) -> [Point; 2] {
                [[-0.5; 3], [0.5; 3]]
            }
            fn rank(&self, _: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
        }
        let mesh = crate::Mesh {
            points: Vec::new(),
            tets: Vec::new(),
            surface: Vec::new(),
        };
        let field = C0Wall;
        let periodic = super::Tets::new(&mesh, &field, 0., [false, false, true]);
        let nonperiodic = super::Tets::new(&mesh, &field, 0., [false; 3]);
        let x = 0.35 - 0.3 * 0.49;
        for z in [-0.51, 0.51] {
            assert!(periodic.distance([x, 0., z], [false; 3]) < 1e-12);
            assert!(periodic.distance([x, 0., z], [false, false, true]) < 1e-12);
            assert!(nonperiodic.distance([x, 0., z], [false; 3]) > 1e-3);
        }
        assert!(periodic.distance([x, 0., 0.49], [false; 3]) < 1e-12);
        // The canonical lower-cap node represents an upper-cap endpoint in
        // this edge's physical image. Its straight wall has zero turning.
        let join = [0.2, 0., -0.5];
        let upper_neighbor = [x, 0., 0.49];
        assert!(
            periodic.sag(
                join,
                periodic.outward(join),
                upper_neighbor,
                periodic.outward(upper_neighbor),
            ) < 1e-12
        );
        assert!(
            periodic.sag(
                upper_neighbor,
                periodic.outward(upper_neighbor),
                join,
                periodic.outward(join),
            ) < 1e-12
        );
        let lower = [0.347, 0., -0.01];
        let upper = [0.347, 0., 0.01];
        assert!(
            periodic.sag(
                lower,
                periodic.outward(lower),
                upper,
                periodic.outward(upper)
            ) > 1e-4
        );
        // A single genuine wall patch is enough to check the sizing path.
        let patch = crate::Mesh {
            points: vec![
                [0.2, 0., 0.5],
                upper_neighbor,
                [0.2, 0.01, 0.5],
                [0.19, 0., 0.49],
            ],
            tets: vec![[0, 2, 1, 3]],
            surface: vec![[0, 1, 2]],
        };
        let adapter = super::Tets::new(&patch, &field, 0., [false, false, true]);
        let sizes = adapter
            .sizes(
                &super::Options {
                    tolerance: 1e-5,
                    min_length: 1e-5,
                    max_length: 0.1,
                    ..Default::default()
                },
                &[[0, 1]],
            )
            .unwrap();
        assert_eq!(sizes[0], 0.1);
        assert_eq!(sizes[1], 0.1);
    }

    #[test]
    fn nonperiodic_seed_keeps_distinct_nearby_vertices() {
        let mesh = crate::Mesh {
            points: vec![[0., 0., 0.], [1e-13, 0., 0.], [0., 0.1, 0.], [0., 0., 0.1]],
            tets: vec![[0, 1, 2, 3]],
            surface: Vec::new(),
        };
        let tets = super::Tets::new(&mesh, &PlaneWave, 0., [false; 3]);
        assert_eq!(tets.points, mesh.points);
        assert_eq!(tets.tets, mesh.tets);
        assert!(crate::determinant(tets.tet_points(tets.tets[0], None)) > 0.);
    }

    #[test]
    fn projection_cannot_move_a_wall_vertex_across_a_periodic_plane() {
        let mesh = crate::Mesh {
            points: Vec::new(),
            tets: Vec::new(),
            surface: Vec::new(),
        };
        let tets = super::Tets::new(&mesh, &PlaneWave, 0., [true; 3]);
        assert!(tets.project([-0.4, -0.5001, 0.23], 0, 0., 0).is_none());
        assert!(
            tets.project([-0.4, -0.4999, 0.23], super::WALL, 0., 0)
                .is_none()
        );
        let point = tets
            .project([-0.4, 0.4999, 0.23], super::WALL, 0., 0)
            .unwrap();
        assert!(point[1] > 0.49 && point[1] < 0.5);
    }

    #[test]
    fn wall_edge_swaps_for_the_shorter_diagonal_only_where_the_solid_is_convex() {
        struct Floor;

        impl crate::geometry::Geometry for Floor {
            fn value(&self, point: Point) -> f64 {
                point[2]
            }
            fn gradient(&self, _point: Point) -> Point {
                [0., 0., 1.]
            }
            fn bounds(&self) -> [Point; 2] {
                [[-3.; 3], [3.; 3]]
            }
            fn rank(&self, _point: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
        }

        // Two elements under the wall facets of a long edge, whose other
        // diagonal is short. `lift` raises the ends of that diagonal.
        let fan = |lift: f64| {
            let points = vec![
                [-1., 0., 0.],
                [1., 0., 0.],
                [0., 0.3, lift],
                [0., -0.3, lift],
                [0., 0., -1.],
            ];
            let tets = [[0, 1, 2, 4], [0, 1, 4, 3]]
                .map(|mut t: [usize; 4]| {
                    if crate::determinant(t.map(|node| points[node])) < 0. {
                        t.swap(0, 1);
                    }
                    t
                })
                .to_vec();
            crate::Mesh {
                points,
                tets,
                surface: vec![[0, 1, 2], [0, 1, 3]],
            }
        };
        let quality = |state: &super::Tets<Floor>| {
            (0..state.tets.len())
                .filter(|&t| state.alive[t])
                .map(|t| super::mmg(state.tet_points(state.tets[t], None)))
                .fold(1., f64::min)
        };

        let flat = fan(0.);
        let mut state = super::Tets::new(&flat, &Floor, 0., [false; 3]);
        let before = quality(&state);
        assert!(state.swap_boundary_edge(0, 1, 1e-6).unwrap());
        assert!(quality(&state) > before);
        assert_eq!(state.live_tetrahedra, 2);
        assert!(state.faces.contains_key(&super::sorted([0, 2, 3])));
        assert!(state.faces.contains_key(&super::sorted([1, 2, 3])));
        assert!(!state.faces.contains_key(&super::sorted([0, 1, 2])));
        assert!(state.edge_faces(0, 1).is_empty());

        // The same fan on the upper z cap is far from the implicit floor.
        // Its new facets must keep the cap label.
        let mut cap = fan(0.);
        for point in &mut cap.points {
            point[2] += 3.;
        }
        let mut state = super::Tets::new(&cap, &Floor, 0., [false; 3]);
        let before = quality(&state);
        assert!(state.swap_boundary_edge(0, 1, 0.).unwrap());
        assert!(quality(&state) > before);
        for facet in [[0, 2, 3], [1, 2, 3]] {
            assert_eq!(state.faces[&super::sorted(facet)], 7);
        }

        // Along a convex edge the swap cuts the element between the two
        // diagonals off the solid: the new diagonal lies 0.05 under the wall.
        let convex = fan(-0.05);
        let volume = |state: &super::Tets<Floor>| -> f64 {
            (0..state.tets.len())
                .filter(|&t| state.alive[t])
                .map(|t| {
                    let signed = crate::determinant(state.tet_points(state.tets[t], None));
                    assert!(signed > 0.);
                    signed
                })
                .sum()
        };
        let mut state = super::Tets::new(&convex, &Floor, 0., [false; 3]);
        assert!(!state.swap_boundary_edge(0, 1, 0.04).unwrap());
        assert_eq!(state.edge_faces(0, 1).len(), 2);
        let (before, solid) = (quality(&state), volume(&state));
        assert!(state.swap_boundary_edge(0, 1, 0.1).unwrap());
        assert!(quality(&state) > before);
        let cut = crate::determinant([0, 1, 2, 3].map(|node| convex.points[node])).abs();
        assert!(cut > 1e-3);
        assert!((solid - volume(&state) - cut).abs() < 1e-12);
        assert_eq!(state.live_tetrahedra, 2);
        assert!(state.edge_faces(0, 1).is_empty());
        assert_eq!(state.edge_faces(2, 3).len(), 2);
        for facet in [[0, 2, 3], [1, 2, 3]] {
            assert_eq!(state.faces[&super::sorted(facet)], 0);
        }

        // Along a reentrant edge the new facets would pass outside the solid.
        let reentrant = fan(0.3);
        let mut state = super::Tets::new(&reentrant, &Floor, 0., [false; 3]);
        assert!(!state.swap_boundary_edge(0, 1, 1.).unwrap());
        assert_eq!(state.edge_faces(0, 1).len(), 2);
    }

    #[test]
    fn near_wall_measures_the_edges_a_vertex_moves() {
        /// A flat wall with a narrow bump, 0.05 high, over `at`.
        struct Bump {
            at: [f64; 2],
        }

        impl Bump {
            fn height(&self, point: Point) -> f64 {
                let (dx, dy) = (point[0] - self.at[0], point[1] - self.at[1]);
                0.05 * (-(dx * dx + dy * dy) / 0.01).exp()
            }
        }

        impl crate::geometry::Geometry for Bump {
            fn value(&self, point: Point) -> f64 {
                point[2] - self.height(point)
            }
            fn gradient(&self, point: Point) -> Point {
                let slope = 200. * self.height(point);
                [
                    slope * (point[0] - self.at[0]),
                    slope * (point[1] - self.at[1]),
                    1.,
                ]
            }
            fn bounds(&self) -> [Point; 2] {
                [[-3.; 3], [3.; 3]]
            }
            fn rank(&self, _point: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
        }

        // Four wall facets around node 0, over an apex inside the solid.
        let points = vec![
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [-1., 0., 0.],
            [0., -1., 0.],
            [0., 0., -1.],
        ];
        let surface = vec![[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 1]];
        let tets = surface
            .iter()
            .map(|f| {
                let mut t = [f[0], f[1], f[2], 5];
                if crate::determinant(t.map(|node| points[node])) < 0. {
                    t.swap(0, 1);
                }
                t
            })
            .collect();
        let mesh = crate::Mesh {
            points,
            tets,
            surface,
        };
        let fits = |at: [f64; 2]| {
            let bump = Bump { at };
            super::Tets::new(&mesh, &bump, 0., [false; 3])
                .near_wall(0, 0.01)
                .unwrap()
        };

        assert!(fits([2.5, 2.5]));
        // The vertex and the facet centroids lie on the wall: only the
        // midpoint of an edge of node 0 sees the bump.
        assert!(!fits([0.5, 0.]));
        // No position of node 0 moves the edge opposite to it.
        assert!(fits([0.5, 0.5]));
    }

    #[test]
    fn pending_wall_projection_makes_safe_partial_progress() {
        struct PendingPlane;

        impl crate::geometry::Geometry for PendingPlane {
            fn value(&self, point: Point) -> f64 {
                -point[2]
            }
            fn gradient(&self, _point: Point) -> Point {
                [0., 0., -1.]
            }
            fn bounds(&self) -> [Point; 2] {
                [[-1.; 3], [1.; 3]]
            }
            fn rank(&self, _point: Point) -> [i64; 3] {
                [0; 3]
            }
            fn band(&self) -> bool {
                false
            }
            fn minimum_quality(&self) -> f64 {
                0.1
            }
        }

        let points = vec![
            [0., 0., 0.2],
            [0.2, 0., 0.05],
            [-0.1, 0.03f64.sqrt(), 0.05],
            [-0.1, -0.03f64.sqrt(), 0.05],
        ];
        let mut tetrahedron = [0, 1, 2, 3];
        if crate::determinant(tetrahedron.map(|node| points[node])) < 0. {
            tetrahedron.swap(1, 2);
        }
        let mesh = crate::Mesh {
            points,
            tets: vec![tetrahedron],
            surface: vec![[0, 1, 2]],
        };
        let mut state = super::Tets::new(&mesh, &PendingPlane, 0., [false; 3]);
        state.pending.push(0);
        state.settle(0.3, 1000).unwrap();
        assert!(
            state.points[0][2] < 0.2,
            "pending wall vertex did not make safe partial progress"
        );
        assert!(state.points[0][2] > 0.);
        assert!(state.pending.contains(&0));
        assert_eq!(state.live_tetrahedra, 1);
        for (tetrahedron, alive) in state.tets.iter().zip(&state.alive) {
            if *alive {
                assert!(super::mmg(state.tet_points(*tetrahedron, None)) >= 0.1);
            }
        }
    }

    #[test]
    fn graded_sizing_reclaims_short_edges_before_exhausting_budget() {
        use crate::geometry::Geometry;
        struct GradedBox {
            fine: f64,
        }
        impl Geometry for GradedBox {
            fn value(&self, _: Point) -> f64 {
                -1.
            }
            fn gradient(&self, _: Point) -> Point {
                [0.; 3]
            }
            fn bounds(&self) -> [Point; 2] {
                [[0.; 3], [1.; 3]]
            }
            fn rank(&self, p: Point) -> [i64; 3] {
                p.map(|x| (x * 1e11).round() as i64)
            }
            fn band(&self) -> bool {
                false
            }
            fn minimum_quality(&self) -> f64 {
                0.1
            }
            fn target_lengths(&self, p: &[Point]) -> Option<Vec<f64>> {
                Some(
                    p.iter()
                        .map(|p| self.fine + (0.6 - self.fine) * p[0])
                        .collect(),
                )
            }
        }
        let mut seed = generate(
            &|_: Point| -1.,
            Options {
                cells: [4; 3],
                optimize_passes: 0,
                minimum_quality: 0.1,
                ..Default::default()
            },
        )
        .unwrap()
        .mesh;
        let maximum = seed.tets.len();
        let o = super::Options {
            min_length: 0.1,
            max_length: 0.6,
            gradation: 0.5,
            iterations: 1,
            quality_guard: 0.1,
            ..Default::default()
        };
        let stats = super::adapt(
            &mut seed,
            &GradedBox { fine: 0.2 },
            0.,
            [false; 3],
            &o,
            maximum,
        )
        .expect("coarsenable bulk must not block refinement under the same cap");
        assert!(stats.splits > 0 && stats.collapses > 0);
        assert!(seed.tets.len() <= maximum);
        let mut volume = 0.;
        for tet in &seed.tets {
            let points = tet.map(|i| seed.points[i]);
            assert!(super::mmg(points) >= 0.1);
            volume += crate::determinant(points) / 6.;
        }
        assert!((volume - 1.).abs() < 1e-12);
        assert!(
            seed.points
                .iter()
                .flatten()
                .all(|&x| (0.0..=1.0).contains(&x))
        );
        println!(
            "cap={maximum}, admitted={}, splits={}, collapses={}",
            seed.tets.len(),
            stats.splits,
            stats.collapses
        );
        let mut insufficient = generate(
            &|_: Point| -1.,
            Options {
                cells: [4; 3],
                optimize_passes: 0,
                minimum_quality: 0.1,
                ..Default::default()
            },
        )
        .unwrap()
        .mesh;
        let error = super::adapt(
            &mut insufficient,
            &GradedBox { fine: 0.1 },
            0.,
            [false; 3],
            &o,
            maximum,
        )
        .expect_err("a genuinely insufficient cap must still fail");
        assert!(error.contains("exceeded max_tetrahedra"), "{error}");
    }

    fn adapt(tolerance: f64) -> Option<super::Options> {
        Some(super::Options {
            tolerance,
            min_length: tolerance,
            max_length: 0.1,
            ..Default::default()
        })
    }

    #[test]
    fn sphere_adapts_with_fewer_tetrahedra_and_exact_walls() {
        let field = |p: Point| dot(p, p).sqrt() - 0.35;
        let base = Options {
            bounds: [[-0.5; 3], [0.5; 3]],
            cells: [24; 3],
            geometry_tolerance: 1e-3,
            optimize_passes: 2,
            minimum_quality: 0.1,
            ..Default::default()
        };
        let lattice = generate(&field, base).unwrap();
        let adapted = generate(
            &field,
            Options {
                adapt: adapt(1e-3),
                ..base
            },
        )
        .unwrap();
        let exact = 4. / 3. * std::f64::consts::PI * 0.35f64.powi(3);
        let d = &adapted.diagnostics;
        assert!(d.maximum_sampled_surface_error <= 1e-3);
        assert!((d.volume / exact - 1.).abs() < 0.01, "{}", d.volume / exact);
        assert!(
            adapted.mesh.tets.len() < lattice.mesh.tets.len(),
            "{} vs {} ({:?})",
            adapted.mesh.tets.len(),
            lattice.mesh.tets.len(),
            d.adapt
        );
        assert!(d.minimum_mmg_quality >= 0.1, "{}", d.minimum_mmg_quality);
    }

    #[test]
    fn periodic_gyroid_band_stays_periodic() {
        let field = |p: Point| {
            let t = std::f64::consts::TAU;
            (t * p[0]).sin() * (t * p[1]).cos()
                + (t * p[1]).sin() * (t * p[2]).cos()
                + (t * p[2]).sin() * (t * p[0]).cos()
        };
        let out = generate(
            &field,
            Options {
                bounds: [[-0.5; 3], [0.5; 3]],
                cells: [24; 3],
                region: Region::Band {
                    lower: -0.55,
                    upper: 0.55,
                },
                periodic: [true; 3],
                geometry_tolerance: 2e-3,
                optimize_passes: 2,
                minimum_quality: 0.1,
                adapt: adapt(2e-3),
                ..Default::default()
            },
        )
        .unwrap();
        assert!(out.periodic_pairs.iter().all(|p| !p.is_empty()));
        assert!(out.diagnostics.maximum_sampled_surface_error <= 2e-3);
    }

    #[test]
    fn moved_survivor_collapse_recomputes_curved_wall_normal() {
        use super::{Geometry, norm, sub, unit};
        struct UnitSphere;
        impl Geometry for UnitSphere {
            fn value(&self, p: Point) -> f64 {
                norm(p) - 0.35
            }
            fn gradient(&self, p: Point) -> Point {
                unit(p)
            }
            fn bounds(&self) -> [Point; 2] {
                [[-0.5; 3], [0.5; 3]]
            }
            fn contains(&self, p: Point) -> bool {
                p.iter().all(|&x| (-0.5..=0.5).contains(&x))
            }
            fn locked(&self, _p: Point) -> [bool; 3] {
                [false; 3]
            }
            fn rank(&self, p: Point) -> [i64; 3] {
                p.map(|x| (x * 1e6).round() as i64)
            }
        }
        let field = |p: Point| norm(p) - 0.35;
        let out = generate(
            &field,
            Options {
                bounds: [[-0.5; 3], [0.5; 3]],
                cells: [10; 3],
                geometry_tolerance: 0.05,
                optimize_passes: 1,
                ..Default::default()
            },
        )
        .unwrap();
        let mut state = super::Tets::new(&out.mesh, &UnitSphere, 0., [false; 3]);
        let unbounded = vec![f64::INFINITY; state.points.len()];
        let adapt_opts = super::Options {
            tolerance: 0.2,
            min_length: 0.01,
            max_length: 1.0,
            gradation: 1.5,
            quality_guard: 0.01,
            layers: 1.0,
            iterations: 1,
        };
        let mut tested = false;
        for [u, v] in state.edges() {
            if state.masks[u] != super::WALL || state.masks[v] != super::WALL {
                continue;
            }
            let pv = state.points[v];
            let pu = state.points[u];
            let old_normal = state.normals[v];
            let moved = unit(std::array::from_fn(|a| 0.5 * (pu[a] + pv[a]))).map(|x| x * 0.35);
            state.set_point(v, moved);
            if state.collapse(u, v, &unbounded, &adapt_opts) {
                let expected = state.outward(state.points[v]);
                assert!(
                    norm(sub(state.normals[v], expected)) < 1e-12,
                    "survivor normal {:?} did not match new coordinates normal {:?}",
                    state.normals[v],
                    expected
                );
                assert!(
                    norm(sub(state.normals[v], old_normal)) > 1e-2,
                    "survivor normal did not change after moving vertex on curved wall"
                );
                tested = true;
                break;
            }
            state.set_point(v, pv);
        }
        assert!(
            tested,
            "failed to exercise moved-survivor collapse on sphere"
        );
    }

    #[test]
    fn fast_mmg_matches_reference_across_scales_and_orientations() {
        let regular = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0.5, 0.75_f64.sqrt(), 0.],
            [0.5, (1.0 / 12.0_f64).sqrt(), (2.0 / 3.0_f64).sqrt()],
        ];
        let skewed = [
            [0.1, -0.2, 0.3],
            [0.45, -0.18, 0.31],
            [0.12, 0.05, 0.34],
            [0.15, -0.19, 0.48],
        ];
        let inverted = [regular[0], regular[2], regular[1], regular[3]];
        let flat = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0.5, 0.5, 0.]];
        assert_eq!(super::mmg(inverted), 0.);
        assert_eq!(super::mmg(flat), 0.);
        for base in [regular, skewed] {
            for scale in [1e-120, 1e-60, 1e-6, 1.0, 1e6, 1e60, 1e120] {
                let p = base.map(|pt| pt.map(|x| x * scale));
                let got = super::mmg(p);
                let expected = if crate::determinant(p) <= 0. {
                    0.
                } else {
                    crate::quality(p).powf(1.5)
                };
                if expected.is_finite() {
                    assert!(
                        (got - expected).abs() <= 1e-12,
                        "scale={scale:e}: got={got} expected={expected}"
                    );
                }
                if scale > 1e-40 && scale < 1e40 {
                    let floor = got * 0.99;
                    let pass = super::mmg_check_threshold(p, floor, floor * floor, false);
                    assert!(pass.is_some());
                    assert!((super::mmg_from_cached_ds(pass.unwrap()) - got).abs() <= 1e-13);
                    let high = (got * 1.01).min(1.0001);
                    if high > got {
                        assert!(super::mmg_check_threshold(p, high, high * high, false).is_none());
                    }
                }
            }
        }
    }

    #[test]
    fn tet_mmg_cache_stays_consistent_through_local_operations() {
        let field = |p: Point| crate::norm(p) - 0.35;
        let out = generate(
            &field,
            Options {
                bounds: [[-0.5; 3], [0.5; 3]],
                cells: [10; 3],
                geometry_tolerance: 0.02,
                optimize_passes: 1,
                ..Default::default()
            },
        )
        .unwrap();
        struct Sphere;
        impl crate::geometry::Geometry for Sphere {
            fn value(&self, p: Point) -> f64 {
                crate::norm(p) - 0.35
            }
            fn gradient(&self, p: Point) -> Point {
                super::unit(p)
            }
            fn bounds(&self) -> [Point; 2] {
                [[-0.5; 3], [0.5; 3]]
            }
            fn rank(&self, p: Point) -> [i64; 3] {
                p.map(|x| (x * 1e11).round() as i64)
            }
            fn band(&self) -> bool {
                false
            }
        }
        let mut state = super::Tets::new(&out.mesh, &Sphere, 0., [false; 3]);
        let check_cache = |s: &super::Tets<Sphere>| {
            assert_eq!(s.tet_mmg.len(), s.tets.len());
            for (t, &tet) in s.tets.iter().enumerate() {
                if s.alive[t] {
                    let expected = super::mmg(s.tet_points(tet, None));
                    assert!(
                        (s.tet_mmg[t] - expected).abs() <= 1e-13,
                        "tet {t}: cached {} != computed {expected}",
                        s.tet_mmg[t]
                    );
                }
            }
        };
        check_cache(&state);
        let opts = super::Options {
            tolerance: 0.01,
            min_length: 0.02,
            max_length: 0.15,
            iterations: 1,
            ..Default::default()
        };
        let edges = state.edges_with_lengths();
        if let Some(&([u, v], _)) = edges.first() {
            let _ = state.split(u, v, opts.quality_guard, true);
        }
        check_cache(&state);
        let edges = state.edges_with_lengths();
        let size = state.sizes_with_lengths(&opts, &edges).unwrap();
        let _ = state.coarsen_with_lengths(&edges, &size, &opts);
        check_cache(&state);
        for [u, v] in state.edges().into_iter().take(64) {
            let _ = state.remove_edge(u, v);
        }
        check_cache(&state);
        for t in 0..state.tets.len().min(64) {
            if state.alive[t] {
                for i in 0..4 {
                    if state.alive[t] && state.swap_face(t, i) {
                        break;
                    }
                }
            }
        }
        check_cache(&state);
        for v in 0..state.points.len() {
            let _ = state.relocate(v, &opts);
        }
        check_cache(&state);
    }
}
