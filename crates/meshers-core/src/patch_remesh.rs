//! Remeshing of a triangle surface made of tagged patches, such as the faces of a
//! CAD solid tessellated one by one.
//!
//! The boundaries between patches are kept as feature curves: a vertex where three
//! patches meet, or where a curve turns sharply, stays where it is; a vertex on a
//! curve moves only along it; a vertex inside a patch stays on that patch. Every
//! moved vertex is projected back onto the input triangles, so the result lies on
//! the input surface, and the sharp edges of the input are edges of the result.
//!
//! The operations are those of isotropic remeshing (M. Botsch and L. Kobbelt, "A
//! remeshing approach to multiresolution modeling", SGP 2004): split long edges,
//! collapse short ones, flip edges towards regular valences and relax vertices in
//! their tangent plane, each guarded so that no triangle folds over.
use crate::bvh::{Tree, bounding_box, closest_on_segment, closest_on_triangle};
use crate::{MeshingError, Point, cross, dot, norm, sub};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

type Result<T> = std::result::Result<T, MeshingError>;

/// A triangle surface with one patch tag per triangle. Triangles wind counter-
/// clockwise seen from outside; coincident vertices must be merged.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PatchSurface {
    pub points: Vec<Point>,
    pub triangles: Vec<[usize; 3]>,
    pub patches: Vec<u32>,
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Longest target edge. With a zero tolerance every target is this length.
    pub max_length: f64,
    /// Shortest target edge, a floor for the curvature sizing.
    pub min_length: f64,
    /// Largest distance between the result and the input surface. Positive: edges
    /// shorten where the input curves, and the result is refused if a sampled
    /// distance exceeds it. Zero: uniform edges and no check.
    pub tolerance: f64,
    /// Largest growth of the target length per unit distance (0.3 is typical);
    /// zero lets it jump.
    pub gradation: f64,
    pub iterations: usize,
    /// Angle between the normals of two triangles of one patch, in degrees, above
    /// which their edge is also kept sharp: it splits the patch. Zero keeps only
    /// the patch boundaries. A crease that does not close a loop or meet a patch
    /// boundary at both ends splits nothing and is not kept.
    pub feature_angle: f64,
}

impl Options {
    /// Uniform edges of length `length`, ten iterations, patch boundaries only.
    #[must_use]
    pub fn uniform(length: f64) -> Self {
        Self {
            max_length: length,
            min_length: length,
            tolerance: 0.,
            gradation: 0.,
            iterations: 10,
            feature_angle: 0.,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Report {
    pub splits: usize,
    pub collapses: usize,
    pub flips: usize,
    /// Vertices that never move: where three patches meet or a curve turns.
    pub corners: usize,
    /// Edges kept sharp: between two patches or across a crease the feature angle
    /// found, or on the boundary of an open surface.
    pub feature_edges: usize,
    pub minimum_quality: f64,
    /// Largest sampled distance from the result to the input: at the edge
    /// midpoints and triangle centroids of the result.
    pub maximum_error: f64,
    /// Largest sampled distance from the input to the result: at the vertices and
    /// triangle centroids of the input. A cut corner shows here.
    pub maximum_coverage_error: f64,
    /// Signed volume when the surface is closed.
    pub volume: Option<f64>,
}

const SPLIT: f64 = 4. / 3.;
const COLLAPSE: f64 = 4. / 5.;
/// Share of the tolerance given to the curvature sizing, leaving room for the
/// estimate's error.
const SIZING_SAFETY: f64 = 0.8;
/// A curve vertex where the curve turns by more than this (degrees) is a corner.
const CORNER_TURN_DEGREES: f64 = 60.;
/// No operation may leave a triangle below this quality.
const QUALITY_FLOOR: f64 = 0.02;
/// Cosine of the largest turn of a triangle's normal an operation may cause.
const FOLD_COSINE: f64 = 0.2;
const PASSES: usize = 64;
const ERROR_ROUNDS: usize = 6;
const OUTSIDE: u32 = u32::MAX;

fn invalid(message: impl Into<String>) -> MeshingError {
    MeshingError::InvalidOptions(message.into())
}

fn failed(message: impl Into<String>) -> MeshingError {
    MeshingError::GenerationFailed(message.into())
}

fn unit(a: Point) -> Point {
    let length = norm(a);
    if length > 0. {
        a.map(|v| v / length)
    } else {
        a
    }
}

fn lerp(a: Point, b: Point, t: f64) -> Point {
    std::array::from_fn(|k| a[k] + t * (b[k] - a[k]))
}

fn distance(a: Point, b: Point) -> f64 {
    norm(sub(a, b))
}

fn normal([a, b, c]: [Point; 3]) -> Point {
    cross(sub(b, a), sub(c, a))
}

fn centroid([a, b, c]: [Point; 3]) -> Point {
    std::array::from_fn(|k| (a[k] + b[k] + c[k]) / 3.)
}

/// `4 sqrt(3) A / (l0^2 + l1^2 + l2^2)`: one for an equilateral triangle.
fn quality(p: [Point; 3]) -> f64 {
    let squares: f64 = (0..3)
        .map(|i| {
            let d = sub(p[(i + 1) % 3], p[i]);
            dot(d, d)
        })
        .sum();
    if squares > 0. {
        2. * 3f64.sqrt() * norm(normal(p)) / squares
    } else {
        0.
    }
}

fn angle(a: Point, b: Point) -> f64 {
    norm(cross(a, b)).atan2(dot(a, b))
}

/// Check indices, coordinates, tags and the topology: every edge in at most two
/// triangles, and in opposite directions when in two.
fn validate(surface: &PatchSurface) -> Result<()> {
    let PatchSurface {
        points,
        triangles,
        patches,
    } = surface;
    if triangles.is_empty() {
        return Err(invalid("the surface has no triangles"));
    }
    if patches.len() != triangles.len() {
        return Err(invalid("give one patch tag per triangle"));
    }
    if patches.contains(&OUTSIDE) {
        return Err(invalid("patch tag 4294967295 is reserved"));
    }
    if points.iter().flatten().any(|v| !v.is_finite()) {
        return Err(invalid("surface points must be finite"));
    }
    let mut directed: HashMap<[usize; 2], usize> = HashMap::with_capacity(3 * triangles.len());
    for t in triangles {
        if t.iter().any(|&v| v >= points.len()) {
            return Err(invalid("triangle index out of range"));
        }
        if t[0] == t[1] || t[1] == t[2] || t[2] == t[0] {
            return Err(invalid("a triangle repeats a vertex"));
        }
        let [a, b, c] = t.map(|i| surface.points[i]);
        let area2 = norm(cross(sub(b, a), sub(c, a)));
        if !area2.is_finite() || area2 == 0. {
            return Err(invalid("triangle must have positive finite area"));
        }
        for i in 0..3 {
            *directed.entry([t[i], t[(i + 1) % 3]]).or_default() += 1;
        }
    }
    if directed.values().any(|&count| count > 1) {
        return Err(invalid(
            "triangles must wind consistently and share each edge at most once",
        ));
    }
    Ok(())
}

/// Ordered so the smallest size comes out of a `BinaryHeap` first.
#[derive(PartialEq)]
struct Smallest(f64, usize);
impl Eq for Smallest {}
impl PartialOrd for Smallest {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Smallest {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.total_cmp(&self.0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Interior(u32),
    Curve(u32),
    Corner,
}

impl Kind {
    fn rank(self) -> u8 {
        match self {
            Self::Interior(_) => 0,
            Self::Curve(_) => 1,
            Self::Corner => 2,
        }
    }
}

struct Region {
    patch: u32,
    triangles: Vec<usize>,
    tree: Tree,
}

struct Curve {
    segments: Vec<[usize; 2]>,
    tree: Tree,
}

/// The input, split into regions (patches, or parts of patches between creases)
/// and the curves between them, with a target length at each vertex.
struct Reference<'a> {
    points: &'a [Point],
    triangles: &'a [[usize; 3]],
    region: Vec<u32>,
    regions: Vec<Region>,
    curves: Vec<Curve>,
    curve_of: HashMap<[u32; 2], u32>,
    kinds: Vec<Kind>,
    sizes: Vec<f64>,
    all: Tree,
}

fn edge_key(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

impl<'a> Reference<'a> {
    fn new(input: &'a PatchSurface, options: &Options) -> Self {
        let PatchSurface {
            points, triangles, ..
        } = input;
        let normals: Vec<Point> = triangles
            .iter()
            .map(|t| unit(normal(t.map(|v| points[v]))))
            .collect();
        // The triangles of each undirected edge.
        let mut edges: HashMap<[usize; 2], Vec<usize>> =
            HashMap::with_capacity(2 * triangles.len());
        for (f, t) in triangles.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                edges.entry([a.min(b), a.max(b)]).or_default().push(f);
            }
        }
        let crease = options.feature_angle.to_radians();
        let sharp = |faces: &[usize]| -> bool {
            faces.len() != 2
                || input.patches[faces[0]] != input.patches[faces[1]]
                || (options.feature_angle > 0.
                    && angle(normals[faces[0]], normals[faces[1]]) > crease)
        };
        // Visit the edges in a fixed order: the neighbour lists set the order of
        // each region's triangles and so its tree, and the same input must give
        // the same mesh.
        let mut sorted: Vec<_> = edges.iter().collect();
        sorted.sort_unstable_by_key(|(edge, _)| **edge);
        // Flood the triangles into regions that no sharp edge crosses.
        let mut neighbours: Vec<Vec<usize>> = vec![Vec::new(); triangles.len()];
        for (_, faces) in &sorted {
            if !sharp(faces) {
                neighbours[faces[0]].push(faces[1]);
                neighbours[faces[1]].push(faces[0]);
            }
        }
        let mut region = vec![OUTSIDE; triangles.len()];
        let mut regions = Vec::new();
        for seed in 0..triangles.len() {
            if region[seed] != OUTSIDE {
                continue;
            }
            let id = regions.len() as u32;
            let mut members = vec![seed];
            region[seed] = id;
            let mut next = 0;
            while next < members.len() {
                for &f in &neighbours[members[next]] {
                    if region[f] == OUTSIDE {
                        region[f] = id;
                        members.push(f);
                    }
                }
                next += 1;
            }
            let boxes: Vec<[Point; 2]> = members
                .iter()
                .map(|&f| bounding_box(triangles[f].map(|v| points[v])))
                .collect();
            regions.push(Region {
                patch: input.patches[seed],
                tree: Tree::new(&boxes),
                triangles: members,
            });
        }
        // Edges between regions, grouped by the pair of regions they separate.
        let mut curve_of: HashMap<[u32; 2], u32> = HashMap::new();
        let mut segments: Vec<Vec<[usize; 2]>> = Vec::new();
        let mut at_vertex: Vec<Vec<(u32, usize)>> = vec![Vec::new(); points.len()];
        for (&[a, b], faces) in sorted {
            let key = match faces.as_slice() {
                [f] => [region[*f], OUTSIDE],
                [f, g] if region[*f] != region[*g] => edge_key(region[*f], region[*g]),
                _ => continue,
            };
            let next = curve_of.len() as u32;
            let curve = *curve_of.entry(key).or_insert(next);
            if curve as usize == segments.len() {
                segments.push(Vec::new());
            }
            segments[curve as usize].push([a, b]);
            at_vertex[a].push((curve, b));
            at_vertex[b].push((curve, a));
        }
        let curves = segments
            .into_iter()
            .map(|segments| {
                let boxes: Vec<[Point; 2]> = segments
                    .iter()
                    .map(|s| bounding_box(s.map(|v| points[v])))
                    .collect();
                Curve {
                    tree: Tree::new(&boxes),
                    segments,
                }
            })
            .collect();
        let mut kinds = vec![Kind::Corner; points.len()];
        for (f, t) in triangles.iter().enumerate() {
            for &v in t {
                if at_vertex[v].is_empty() {
                    kinds[v] = Kind::Interior(region[f]);
                }
            }
        }
        let turn = CORNER_TURN_DEGREES.to_radians();
        for (v, ends) in at_vertex.iter().enumerate() {
            if let [(c, a), (d, b)] = ends.as_slice()
                && c == d
                && angle(sub(points[v], points[*a]), sub(points[*b], points[v])) <= turn
            {
                kinds[v] = Kind::Curve(*c);
            }
        }
        let all_boxes: Vec<[Point; 2]> = triangles
            .iter()
            .map(|t| bounding_box(t.map(|v| points[v])))
            .collect();
        let mut reference = Self {
            points,
            triangles,
            region,
            regions,
            curves,
            curve_of,
            kinds,
            sizes: Vec::new(),
            all: Tree::new(&all_boxes),
        };
        reference.sizes = reference.sizing(&edges, &normals, &at_vertex, options);
        reference
    }

    /// Target length at each vertex: the longest edge, shortened where the surface
    /// or a curve bends so a triangle sags by less than the tolerance, then limited
    /// in growth.
    fn sizing(
        &self,
        edges: &HashMap<[usize; 2], Vec<usize>>,
        normals: &[Point],
        at_vertex: &[Vec<(u32, usize)>],
        o: &Options,
    ) -> Vec<f64> {
        let points = self.points;
        let mut sizes = vec![o.max_length; points.len()];
        if o.tolerance > 0. {
            let mut curvature = vec![0f64; points.len()];
            let centroids: Vec<Point> = self
                .triangles
                .iter()
                .map(|t| centroid(t.map(|v| points[v])))
                .collect();
            for (&[a, b], faces) in edges {
                if let [f, g] = faces.as_slice()
                    && self.region[*f] == self.region[*g]
                {
                    let span = distance(centroids[*f], centroids[*g]);
                    if span > 0. {
                        let kappa = angle(normals[*f], normals[*g]) / span;
                        curvature[a] = curvature[a].max(kappa);
                        curvature[b] = curvature[b].max(kappa);
                    }
                }
            }
            for (v, ends) in at_vertex.iter().enumerate() {
                if let [(_, a), (_, b)] = ends.as_slice() {
                    let (u, w) = (sub(points[v], points[*a]), sub(points[*b], points[v]));
                    let span = 0.5 * (norm(u) + norm(w));
                    if span > 0. {
                        curvature[v] = curvature[v].max(angle(u, w) / span);
                    }
                }
            }
            for (size, kappa) in sizes.iter_mut().zip(curvature) {
                // A triangle of side l on a sphere of radius 1/kappa sags by about
                // kappa l^2 / 6 at its centroid.
                if kappa > 0. {
                    let fits = (6. * SIZING_SAFETY * o.tolerance / kappa).sqrt();
                    *size = size.min(fits).max(o.min_length);
                }
            }
        }
        if o.gradation > 0. {
            let mut around: Vec<Vec<usize>> = vec![Vec::new(); points.len()];
            for &[a, b] in edges.keys() {
                around[a].push(b);
                around[b].push(a);
            }
            let mut heap: BinaryHeap<Smallest> = sizes
                .iter()
                .enumerate()
                .map(|(v, &s)| Smallest(s, v))
                .collect();
            while let Some(Smallest(s, v)) = heap.pop() {
                if s > sizes[v] {
                    continue;
                }
                for &w in &around[v] {
                    let limit = s + o.gradation * distance(points[v], points[w]);
                    if limit < sizes[w] {
                        sizes[w] = limit;
                        heap.push(Smallest(limit, w));
                    }
                }
            }
        }
        sizes
    }

    /// Closest point on the region or curve of a vertex, and the target length
    /// there. A corner does not move.
    fn project(&self, kind: Kind, p: Point) -> Option<(Point, f64)> {
        let points = self.points;
        match kind {
            Kind::Interior(r) => {
                let region = &self.regions[r as usize];
                let (_, _, (q, t)) = region.tree.closest(p, |i| {
                    let t = self.triangles[region.triangles[i]];
                    let (q, _) = closest_on_triangle(p, t.map(|v| points[v]));
                    let d = sub(p, q);
                    (dot(d, d), (q, t))
                })?;
                Some((
                    q,
                    t.iter()
                        .map(|&v| self.sizes[v])
                        .fold(f64::INFINITY, f64::min),
                ))
            }
            Kind::Curve(c) => {
                let curve = &self.curves[c as usize];
                let (_, _, (q, s)) = curve.tree.closest(p, |i| {
                    let s = curve.segments[i];
                    let q = closest_on_segment(p, s.map(|v| points[v]));
                    let d = sub(p, q);
                    (dot(d, d), (q, s))
                })?;
                Some((q, self.sizes[s[0]].min(self.sizes[s[1]])))
            }
            Kind::Corner => None,
        }
    }

    fn distance_to_surface(&self, p: Point) -> f64 {
        self.all
            .closest(p, |f| {
                let (q, _) = closest_on_triangle(p, self.triangles[f].map(|v| self.points[v]));
                let d = sub(p, q);
                (dot(d, d), ())
            })
            .map_or(f64::INFINITY, |(_, squared, ())| squared.sqrt())
    }
}

/// The surface being remeshed. Triangles are killed in place and vertices left
/// without triangles, so indices stay valid until [`Mesh::compact`].
struct Mesh {
    points: Vec<Point>,
    kinds: Vec<Kind>,
    sizes: Vec<f64>,
    faces: Vec<[usize; 3]>,
    regions: Vec<u32>,
    alive: Vec<bool>,
    around: Vec<Vec<usize>>,
}

impl Mesh {
    fn new(reference: &Reference<'_>) -> Self {
        let mut around = vec![Vec::new(); reference.points.len()];
        for (f, t) in reference.triangles.iter().enumerate() {
            for &v in t {
                around[v].push(f);
            }
        }
        Self {
            points: reference.points.to_vec(),
            kinds: reference.kinds.clone(),
            sizes: reference.sizes.clone(),
            faces: reference.triangles.to_vec(),
            regions: reference.region.clone(),
            alive: vec![true; reference.triangles.len()],
            around,
        }
    }

    fn corners(&self, f: usize) -> [Point; 3] {
        self.faces[f].map(|v| self.points[v])
    }

    fn edge_faces(&self, u: usize, v: usize) -> Vec<usize> {
        self.around[u]
            .iter()
            .copied()
            .filter(|&f| self.faces[f].contains(&v))
            .collect()
    }

    fn neighbours(&self, u: usize) -> Vec<usize> {
        let mut out: Vec<usize> = self.around[u]
            .iter()
            .flat_map(|&f| self.faces[f])
            .filter(|&w| w != u)
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The pair of regions an edge separates, or `None` inside a region.
    fn feature(&self, u: usize, v: usize) -> Option<[u32; 2]> {
        match self.edge_faces(u, v).as_slice() {
            [f] => Some([self.regions[*f], OUTSIDE]),
            [f, g] if self.regions[*f] != self.regions[*g] => {
                Some(edge_key(self.regions[*f], self.regions[*g]))
            }
            _ => None,
        }
    }

    fn target(&self, u: usize, v: usize) -> f64 {
        0.5 * (self.sizes[u] + self.sizes[v])
    }

    fn edges(&self) -> Vec<[usize; 2]> {
        let mut edges: Vec<[usize; 2]> = self
            .faces
            .iter()
            .zip(&self.alive)
            .filter(|(_, alive)| **alive)
            .flat_map(|(t, _)| {
                (0..3).map(move |i| [t[i].min(t[(i + 1) % 3]), t[i].max(t[(i + 1) % 3])])
            })
            .collect();
        edges.sort_unstable();
        edges.dedup();
        edges
    }

    fn add_face(&mut self, face: [usize; 3], region: u32) -> usize {
        let f = self.faces.len();
        self.faces.push(face);
        self.regions.push(region);
        self.alive.push(true);
        for v in face {
            self.around[v].push(f);
        }
        f
    }

    /// Whether moving the vertices in `moved` keeps every triangle around them
    /// unfolded and above the quality floor.
    fn keeps_shape(&self, moved: &[(usize, Point)], skip: &[usize]) -> bool {
        let at = |v: usize| {
            moved
                .iter()
                .find(|(w, _)| *w == v)
                .map_or(self.points[v], |&(_, p)| p)
        };
        let mut faces: Vec<usize> = moved
            .iter()
            .flat_map(|&(v, _)| self.around[v].iter().copied())
            .collect();
        faces.sort_unstable();
        faces.dedup();
        faces.into_iter().filter(|f| !skip.contains(f)).all(|f| {
            let before = unit(normal(self.corners(f)));
            let after = self.faces[f].map(at);
            dot(unit(normal(after)), before) > FOLD_COSINE && quality(after) > QUALITY_FLOOR
        })
    }

    /// Split at the midpoint, projected onto the region or curve of the edge.
    fn split(&mut self, reference: &Reference<'_>, u: usize, v: usize) -> bool {
        let faces = self.edge_faces(u, v);
        let kind = match self.feature(u, v) {
            None => Kind::Interior(self.regions[faces[0]]),
            Some(key) => reference
                .curve_of
                .get(&key)
                .map_or(Kind::Corner, |&c| Kind::Curve(c)),
        };
        let middle = lerp(self.points[u], self.points[v], 0.5);
        let (projected, size) = reference
            .project(kind, middle)
            .unwrap_or((middle, self.target(u, v)));
        // The halves of each triangle, with the new vertex at `p`.
        let halves = |p: Point| -> Vec<[Point; 3]> {
            faces
                .iter()
                .flat_map(|&f| {
                    let t = self.faces[f];
                    let i = (0..3).find(|&i| t[i] != u && t[i] != v).unwrap();
                    let (x, y, w) = (t[(i + 1) % 3], t[(i + 2) % 3], t[i]);
                    let [px, py, pw] = [x, y, w].map(|k| self.points[k]);
                    [[px, p, pw], [p, py, pw]]
                })
                .collect()
        };
        let folds = |p: Point| {
            faces.iter().zip(halves(p).chunks(2)).any(|(&f, pair)| {
                let before = unit(normal(self.corners(f)));
                pair.iter()
                    .any(|&h| dot(unit(normal(h)), before) <= FOLD_COSINE)
            })
        };
        let p = if folds(projected) { middle } else { projected };
        let m = self.points.len();
        self.points.push(p);
        self.kinds.push(kind);
        self.sizes.push(size);
        self.around.push(Vec::new());
        for f in faces {
            let t = self.faces[f];
            let i = (0..3).find(|&i| t[i] != u && t[i] != v).unwrap();
            let (x, y, w) = (t[(i + 1) % 3], t[(i + 2) % 3], t[i]);
            self.faces[f] = [x, m, w];
            self.around[y].retain(|&g| g != f);
            self.around[m].push(f);
            self.add_face([m, y, w], self.regions[f]);
        }
        true
    }

    /// Collapse `u` onto `v`, if the kinds allow it and nothing folds or grows long.
    fn collapse(&mut self, u: usize, v: usize) -> bool {
        let feature = self.feature(u, v);
        let allowed = match self.kinds[u] {
            Kind::Corner => false,
            Kind::Interior(_) => feature.is_none(),
            Kind::Curve(c) => {
                feature.is_some()
                    && matches!(self.kinds[v], Kind::Corner | Kind::Curve(_))
                    && (self.kinds[v] == Kind::Corner || self.kinds[v] == Kind::Curve(c))
            }
        };
        if !allowed {
            return false;
        }
        let shared = self.edge_faces(u, v);
        let opposite: Vec<usize> = shared
            .iter()
            .map(|&f| *self.faces[f].iter().find(|&&w| w != u && w != v).unwrap())
            .collect();
        // Link condition: the only common neighbours are the opposite corners.
        let (nu, nv) = (self.neighbours(u), self.neighbours(v));
        let common = nu.iter().filter(|w| nv.binary_search(w).is_ok()).count();
        if common != opposite.len() || opposite.iter().any(|&w| self.around[w].len() <= 3) {
            return false;
        }
        let p = self.points[v];
        if nu
            .iter()
            .any(|&w| w != v && distance(p, self.points[w]) > SPLIT * self.target(v, w))
        {
            return false;
        }
        if !self.keeps_shape(&[(u, p)], &shared) {
            return false;
        }
        for &f in &shared {
            self.alive[f] = false;
            for w in self.faces[f] {
                self.around[w].retain(|&g| g != f);
            }
        }
        for f in std::mem::take(&mut self.around[u]) {
            for w in &mut self.faces[f] {
                if *w == u {
                    *w = v;
                }
            }
            self.around[v].push(f);
        }
        true
    }

    fn boundary(&self, v: usize) -> bool {
        self.neighbours(v).len() > self.around[v].len()
    }

    fn valence_error(&self, v: usize, change: i64) -> i64 {
        if self.kinds[v] == Kind::Corner {
            return 0;
        }
        let boundary = self.boundary(v);
        let valence = self.around[v].len() as i64 + i64::from(boundary) + change;
        let target = if boundary { 4 } else { 6 };
        (valence - target).pow(2)
    }

    /// Flip an edge inside a region when that brings its four vertices closer to
    /// regular valences without folding or spoiling a triangle.
    fn flip(&mut self, u: usize, v: usize) -> bool {
        if self.feature(u, v).is_some() {
            return false;
        }
        let shared = self.edge_faces(u, v);
        let [f, g] = shared[..] else { return false };
        let directed = |face: [usize; 3], a: usize, b: usize| {
            (0..3).any(|i| face[i] == a && face[(i + 1) % 3] == b)
        };
        let (f, g) = if directed(self.faces[f], u, v) {
            (f, g)
        } else {
            (g, f)
        };
        let a = *self.faces[f].iter().find(|&&w| w != u && w != v).unwrap();
        let b = *self.faces[g].iter().find(|&&w| w != u && w != v).unwrap();
        if a == b
            || self.around[u].len() <= 3
            || self.around[v].len() <= 3
            || self.neighbours(a).contains(&b)
        {
            return false;
        }
        let before = self.valence_error(u, 0)
            + self.valence_error(v, 0)
            + self.valence_error(a, 0)
            + self.valence_error(b, 0);
        let after = self.valence_error(u, -1)
            + self.valence_error(v, -1)
            + self.valence_error(a, 1)
            + self.valence_error(b, 1);
        if after >= before {
            return false;
        }
        let new = [[u, b, a], [v, a, b]].map(|t| t.map(|w| self.points[w]));
        let old = [self.corners(f), self.corners(g)];
        let up = unit(std::array::from_fn(|k| {
            normal(old[0])[k] + normal(old[1])[k]
        }));
        let worst = old
            .iter()
            .map(|&t| quality(t))
            .fold(f64::INFINITY, f64::min);
        if new.iter().any(|&t| {
            dot(unit(normal(t)), up) <= 1. - FOLD_COSINE
                || quality(t) < (0.5 * worst).max(QUALITY_FLOOR)
        }) {
            return false;
        }
        self.faces[f] = [u, b, a];
        self.faces[g] = [v, a, b];
        self.around[u].retain(|&h| h != g);
        self.around[v].retain(|&h| h != f);
        self.around[a].push(g);
        self.around[b].push(f);
        true
    }

    /// Move a vertex to the centroid of its neighbours in its tangent plane, or
    /// to the midpoint of its two neighbours along its curve, then project it.
    fn relax(&mut self, reference: &Reference<'_>, v: usize) -> bool {
        let target = match self.kinds[v] {
            Kind::Corner => return false,
            Kind::Interior(_) => {
                let around = self.neighbours(v);
                if around.is_empty() {
                    return false;
                }
                let n = around.len() as f64;
                let q: Point = std::array::from_fn(|k| {
                    around.iter().map(|&w| self.points[w][k]).sum::<f64>() / n
                });
                let up = unit(
                    self.around[v]
                        .iter()
                        .map(|&f| normal(self.corners(f)))
                        .fold([0.; 3], |s, x| std::array::from_fn(|k| s[k] + x[k])),
                );
                let offset = dot(sub(self.points[v], q), up);
                std::array::from_fn(|k| q[k] + offset * up[k])
            }
            Kind::Curve(c) => {
                let along: Vec<usize> = self
                    .neighbours(v)
                    .into_iter()
                    .filter(|&w| {
                        self.feature(v, w)
                            .and_then(|key| reference.curve_of.get(&key))
                            .is_some_and(|&d| d == c)
                    })
                    .collect();
                let [a, b] = along[..] else { return false };
                lerp(self.points[a], self.points[b], 0.5)
            }
        };
        let Some((p, size)) = reference.project(self.kinds[v], target) else {
            return false;
        };
        if !self.keeps_shape(&[(v, p)], &[]) {
            return false;
        }
        self.points[v] = p;
        self.sizes[v] = size;
        true
    }

    /// The live triangles with their patch tags, the kinds of their vertices and
    /// the region of each triangle.
    fn compact(&self, reference: &Reference<'_>) -> (PatchSurface, Vec<Kind>, Vec<u32>) {
        let mut index = vec![usize::MAX; self.points.len()];
        let mut surface = PatchSurface::default();
        let mut kinds = Vec::new();
        let mut regions = Vec::new();
        for (f, t) in self.faces.iter().enumerate() {
            if !self.alive[f] {
                continue;
            }
            let face = t.map(|v| {
                if index[v] == usize::MAX {
                    index[v] = surface.points.len();
                    surface.points.push(self.points[v]);
                    kinds.push(self.kinds[v]);
                }
                index[v]
            });
            surface.triangles.push(face);
            surface
                .patches
                .push(reference.regions[self.regions[f] as usize].patch);
            regions.push(self.regions[f]);
        }
        (surface, kinds, regions)
    }
}

/// Sampled distances from the result to the input and back; see [`Report`].
fn sampled_errors(
    reference: &Reference<'_>,
    mesh: &PatchSurface,
    edges: impl Iterator<Item = [usize; 2]>,
) -> (f64, f64) {
    let points = &mesh.points;
    let centers = mesh
        .triangles
        .iter()
        .map(|t| centroid(t.map(|v| points[v])));
    // A boundary edge has no opposite face to supply the reverse direction.
    let midpoints = edges.map(|[a, b]| lerp(points[a], points[b], 0.5));
    let forward = centers
        .chain(midpoints)
        .map(|p| reference.distance_to_surface(p))
        .fold(0., f64::max);
    let boxes: Vec<[Point; 2]> = mesh
        .triangles
        .iter()
        .map(|t| bounding_box(t.map(|v| points[v])))
        .collect();
    let tree = Tree::new(&boxes);
    let to_mesh = |p: Point| {
        tree.closest(p, |f| {
            let (q, _) = closest_on_triangle(p, mesh.triangles[f].map(|v| points[v]));
            let d = sub(p, q);
            (dot(d, d), ())
        })
        .map_or(f64::INFINITY, |(_, squared, ())| squared.sqrt())
    };
    let backward = reference
        .points
        .iter()
        .copied()
        .chain(
            reference
                .triangles
                .iter()
                .map(|t| centroid(t.map(|v| reference.points[v]))),
        )
        .map(to_mesh)
        .fold(0., f64::max);
    (forward, backward)
}

/// Remesh `input` towards the target lengths, keeping its patch boundaries (and,
/// with a feature angle, its creases) as sharp edges.
///
/// # Errors
/// Invalid options or input, or a result farther from the input than the
/// tolerance.
pub fn remesh(input: &PatchSurface, options: &Options) -> Result<(PatchSurface, Report)> {
    let o = options;
    let positive = |v: f64| v.is_finite() && v > 0.;
    if !positive(o.max_length) || !positive(o.min_length) || o.min_length > o.max_length {
        return Err(invalid(
            "lengths must be finite, positive and min_length <= max_length",
        ));
    }
    if !(o.tolerance.is_finite() && o.tolerance >= 0.)
        || !(o.gradation.is_finite() && o.gradation >= 0.)
    {
        return Err(invalid(
            "tolerance and gradation must be finite and non-negative",
        ));
    }
    if !(o.feature_angle.is_finite() && (0. ..180.).contains(&o.feature_angle)) {
        return Err(invalid("feature_angle must be in [0, 180) degrees"));
    }
    validate(input)?;
    let reference = Reference::new(input, o);
    let mut mesh = Mesh::new(&reference);
    let mut report = Report::default();
    let split_long = |mesh: &mut Mesh, report: &mut Report| {
        for _ in 0..PASSES {
            let mut long: Vec<(f64, [usize; 2])> = mesh
                .edges()
                .into_iter()
                .filter_map(|[u, v]| {
                    let ratio = distance(mesh.points[u], mesh.points[v]) / mesh.target(u, v);
                    (ratio > SPLIT).then_some((ratio, [u, v]))
                })
                .collect();
            if long.is_empty() {
                break;
            }
            long.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
            for (_, [u, v]) in long {
                if !mesh.edge_faces(u, v).is_empty() && mesh.split(&reference, u, v) {
                    report.splits += 1;
                }
            }
        }
    };
    for _ in 0..o.iterations {
        split_long(&mut mesh, &mut report);
        for _ in 0..PASSES {
            let mut short: Vec<(f64, [usize; 2])> = mesh
                .edges()
                .into_iter()
                .filter_map(|[u, v]| {
                    let ratio = distance(mesh.points[u], mesh.points[v]) / mesh.target(u, v);
                    (ratio < COLLAPSE).then_some((ratio, [u, v]))
                })
                .collect();
            short.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            let mut changed = 0;
            for (_, [u, v]) in short {
                if mesh.edge_faces(u, v).is_empty()
                    || distance(mesh.points[u], mesh.points[v]) >= COLLAPSE * mesh.target(u, v)
                {
                    continue;
                }
                let (u, v) = if mesh.kinds[u].rank() > mesh.kinds[v].rank() {
                    (v, u)
                } else {
                    (u, v)
                };
                if mesh.collapse(u, v) || mesh.collapse(v, u) {
                    changed += 1;
                }
            }
            report.collapses += changed;
            if changed == 0 {
                break;
            }
        }
        for [u, v] in mesh.edges() {
            if mesh.edge_faces(u, v).len() == 2 && mesh.flip(u, v) {
                report.flips += 1;
            }
        }
        for v in 0..mesh.points.len() {
            if !mesh.around[v].is_empty() {
                mesh.relax(&reference, v);
            }
        }
    }
    if o.tolerance > 0. {
        // Split the edges whose midpoint, or whose triangle's centroid, is too far.
        for _ in 0..ERROR_ROUNDS {
            let mut far = Vec::new();
            for f in (0..mesh.faces.len()).filter(|&f| mesh.alive[f]) {
                let t = mesh.faces[f];
                let p = mesh.corners(f);
                if reference.distance_to_surface(centroid(p)) > o.tolerance {
                    let longest = (0..3)
                        .max_by(|&i, &j| {
                            distance(p[i], p[(i + 1) % 3])
                                .total_cmp(&distance(p[j], p[(j + 1) % 3]))
                        })
                        .unwrap();
                    far.push([t[longest], t[(longest + 1) % 3]]);
                }
                for i in 0..3 {
                    if reference.distance_to_surface(lerp(p[i], p[(i + 1) % 3], 0.5)) > o.tolerance
                    {
                        far.push([t[i], t[(i + 1) % 3]]);
                    }
                }
            }
            if far.is_empty() {
                break;
            }
            for [u, v] in far {
                if !mesh.edge_faces(u, v).is_empty()
                    && distance(mesh.points[u], mesh.points[v]) > o.min_length
                    && mesh.split(&reference, u, v)
                {
                    report.splits += 1;
                }
            }
            for v in 0..mesh.points.len() {
                if !mesh.around[v].is_empty() {
                    mesh.relax(&reference, v);
                }
            }
        }
    }
    let (surface, kinds, regions) = mesh.compact(&reference);
    validate(&surface).map_err(|e| failed(format!("remeshing broke the surface: {e}")))?;
    report.corners = kinds.iter().filter(|&&k| k == Kind::Corner).count();
    let mut edges: HashMap<[usize; 2], Vec<u32>> =
        HashMap::with_capacity(2 * surface.triangles.len());
    for (t, &region) in surface.triangles.iter().zip(&regions) {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            edges.entry([a.min(b), a.max(b)]).or_default().push(region);
        }
    }
    report.feature_edges = edges
        .values()
        .filter(|p| p.len() != 2 || p[0] != p[1])
        .count();
    let closed = edges.values().all(|p| p.len() == 2);
    report.volume = closed.then(|| {
        surface
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| surface.points[v]);
                dot(a, cross(b, c)) / 6.
            })
            .sum()
    });
    report.minimum_quality = surface
        .triangles
        .iter()
        .map(|t| quality(t.map(|v| surface.points[v])))
        .fold(f64::INFINITY, f64::min);
    (report.maximum_error, report.maximum_coverage_error) =
        sampled_errors(&reference, &surface, edges.keys().copied());
    let error = report.maximum_error.max(report.maximum_coverage_error);
    if o.tolerance > 0. && (error.is_nan() || error > o.tolerance) {
        return Err(failed(format!(
            "sampled surface error {error} exceeds the tolerance {}; lower min_length or raise iterations",
            o.tolerance
        )));
    }
    Ok((surface, report))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn open_boundary_midpoint_error_is_independent_of_vertex_numbering() {
        // Only the hypotenuse midpoint lies beyond the reference among the
        // three edge midpoints and centroid. Its distance is 0.25 / sqrt(2).
        let input = PatchSurface {
            points: vec![[0., 0.75, 0.], [0., 0., 0.], [0.75, 0., 0.]],
            triangles: vec![[0, 1, 2]],
            patches: vec![1],
        };
        let reference = Reference::new(&input, &Options::uniform(1.));
        let mut mesh = PatchSurface {
            points: vec![[0., 1., 0.], [0., 0., 0.], [1., 0., 0.]],
            triangles: vec![[0, 1, 2]],
            patches: vec![1],
        };
        for _ in 0..3 {
            let edges = [[0, 1], [0, 2], [1, 2]];
            let (error, _) = sampled_errors(&reference, &mesh, edges.into_iter());
            assert!((error - 0.25 / 2_f64.sqrt()).abs() < 1e-14);
            mesh.points.rotate_left(1);
        }
    }

    /// Twelve triangles, one patch per face of the box `[0, s]^3`.
    fn tagged_cube(s: f64) -> PatchSurface {
        let points: Vec<Point> = (0..8)
            .map(|i| {
                [
                    f64::from(i & 1),
                    f64::from((i >> 1) & 1),
                    f64::from((i >> 2) & 1),
                ]
                .map(|v| v * s)
            })
            .collect();
        // Outward quads.
        let quads = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let mut surface = PatchSurface {
            points,
            ..PatchSurface::default()
        };
        for (patch, q) in quads.iter().enumerate() {
            surface.triangles.push([q[0], q[1], q[2]]);
            surface.triangles.push([q[0], q[2], q[3]]);
            surface.patches.extend([patch as u32 * 10; 2]);
        }
        surface
    }

    fn patch_areas(surface: &PatchSurface) -> HashMap<u32, f64> {
        let mut areas = HashMap::new();
        for (t, &patch) in surface.triangles.iter().zip(&surface.patches) {
            *areas.entry(patch).or_insert(0.) += 0.5 * norm(normal(t.map(|v| surface.points[v])));
        }
        areas
    }

    fn check_cube(surface: &PatchSurface, report: &Report, s: f64, length: f64) {
        assert_eq!(report.corners, 8);
        assert!((report.volume.unwrap() - s.powi(3)).abs() < 1e-9 * s.powi(3));
        let area: f64 = patch_areas(surface).values().sum();
        assert!((area - 6. * s * s).abs() < 1e-9 * s * s, "area {area}");
        // Every vertex lies on the cube, and every corner of the cube is a vertex.
        for p in &surface.points {
            let off = p
                .iter()
                .map(|&x| x.min(s - x).max(0.))
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-12 * s, "vertex {p:?} off the cube");
        }
        for i in 0..8 {
            let corner = [
                f64::from(i & 1),
                f64::from((i >> 1) & 1),
                f64::from((i >> 2) & 1),
            ]
            .map(|v| v * s);
            assert!(
                surface
                    .points
                    .iter()
                    .any(|&p| distance(p, corner) < 1e-12 * s)
            );
        }
        assert!(report.maximum_error < 1e-9 * s);
        assert!(report.maximum_coverage_error < 1e-9 * s);
        assert!(
            report.minimum_quality > 0.4,
            "quality {}",
            report.minimum_quality
        );
        let mut lengths = Vec::new();
        for t in &surface.triangles {
            for i in 0..3 {
                lengths.push(distance(
                    surface.points[t[i]],
                    surface.points[t[(i + 1) % 3]],
                ));
            }
        }
        let mean = lengths.iter().sum::<f64>() / lengths.len() as f64;
        assert!(
            (0.75 * length..1.25 * length).contains(&mean),
            "mean edge {mean}"
        );
    }

    #[test]
    fn a_tagged_cube_keeps_its_edges_and_corners() {
        for s in [1e-6, 1., 1e3] {
            let (surface, report) = remesh(&tagged_cube(s), &Options::uniform(0.1 * s)).unwrap();
            check_cube(&surface, &report, s, 0.1 * s);
            for area in patch_areas(&surface).values() {
                assert!((area - s * s).abs() < 1e-9 * s * s, "patch area {area}");
            }
            // Each of the 12 edges is cut in 8 to 13 segments: lengths 0.8 to 4/3 of the target.
            assert!(
                (96..=156).contains(&report.feature_edges),
                "{}",
                report.feature_edges
            );
            let tags: std::collections::BTreeSet<u32> = surface.patches.iter().copied().collect();
            assert_eq!(
                tags.into_iter().collect::<Vec<_>>(),
                [0, 10, 20, 30, 40, 50]
            );
        }
    }

    #[test]
    fn a_feature_angle_finds_the_edges_of_an_untagged_cube() {
        let mut cube = tagged_cube(2.);
        cube.patches.fill(7);
        let options = Options {
            feature_angle: 30.,
            ..Options::uniform(0.25)
        };
        let (surface, report) = remesh(&cube, &options).unwrap();
        check_cube(&surface, &report, 2., 0.25);
        assert!(surface.patches.iter().all(|&p| p == 7));
        assert!((96..=156).contains(&report.feature_edges));
        // Without the angle the faces merge into one patch with no feature, and
        // the remesher may cut the cube's edges: it is told nothing about them.
        let (_, plain) = remesh(&cube, &Options::uniform(0.25)).unwrap();
        assert_eq!(plain.feature_edges, 0);
    }

    /// Closed cylinder of radius `r` and height `h`: side, bottom and top patches,
    /// `n` segments around, the side cut in `layers` rows.
    fn cylinder(r: f64, h: f64, n: usize, layers: usize) -> PatchSurface {
        let mut s = PatchSurface::default();
        for j in 0..=layers {
            for i in 0..n {
                let a = std::f64::consts::TAU * i as f64 / n as f64;
                s.points
                    .push([r * a.cos(), r * a.sin(), h * j as f64 / layers as f64]);
            }
        }
        let ring = |j: usize, i: usize| j * n + i % n;
        for j in 0..layers {
            for i in 0..n {
                s.triangles
                    .push([ring(j, i), ring(j, i + 1), ring(j + 1, i + 1)]);
                s.triangles
                    .push([ring(j, i), ring(j + 1, i + 1), ring(j + 1, i)]);
                s.patches.extend([1, 1]);
            }
        }
        let bottom = s.points.len();
        s.points.push([0., 0., 0.]);
        let top = s.points.len();
        s.points.push([0., 0., h]);
        for i in 0..n {
            s.triangles.push([bottom, ring(0, i + 1), ring(0, i)]);
            s.triangles
                .push([top, ring(layers, i), ring(layers, i + 1)]);
            s.patches.extend([2, 3]);
        }
        s
    }

    #[test]
    fn a_cylinder_keeps_its_rims_and_meets_the_tolerance() {
        let (r, h) = (1., 2.);
        let input = cylinder(r, h, 720, 40);
        let tolerance = 0.005;
        let options = Options {
            max_length: 0.3,
            min_length: 0.01,
            tolerance,
            gradation: 0.3,
            ..Options::uniform(0.3)
        };
        let (surface, report) = remesh(&input, &options).unwrap();
        assert!(report.maximum_error.max(report.maximum_coverage_error) <= tolerance);
        assert!(
            report.minimum_quality > 0.3,
            "quality {}",
            report.minimum_quality
        );
        // The rims are curves: every vertex on a rim is on the circle and at the
        // height of its cap.
        for (t, &patch) in surface.triangles.iter().zip(&surface.patches) {
            for &v in t {
                let p = surface.points[v];
                let radial = p[0].hypot(p[1]);
                match patch {
                    1 => assert!((radial - r).abs() < 1e-4, "side vertex at radius {radial}"),
                    2 => assert!(p[2].abs() < 1e-12),
                    _ => assert!((p[2] - h).abs() < 1e-12),
                }
            }
        }
        let exact = std::f64::consts::PI * r * r * h;
        assert!((report.volume.unwrap() - exact).abs() < 0.01 * exact);
        // Fewer triangles than the 2 x 720 x 41 of the input.
        assert!(surface.triangles.len() < input.triangles.len() / 4);
        // The same input gives the same mesh.
        let (again, _) = remesh(&input, &options).unwrap();
        assert_eq!(again.points, surface.points);
        assert_eq!(again.triangles, surface.triangles);
    }

    #[test]
    fn an_open_square_keeps_its_boundary() {
        // Unit square in two triangles: its boundary is a feature curve.
        let input = PatchSurface {
            points: vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]],
            triangles: vec![[0, 1, 2], [0, 2, 3]],
            patches: vec![0, 0],
        };
        let (surface, report) = remesh(&input, &Options::uniform(0.1)).unwrap();
        assert_eq!(report.volume, None);
        assert_eq!(report.corners, 4);
        let area: f64 = patch_areas(&surface).values().sum();
        assert!((area - 1.).abs() < 1e-12);
        assert!(surface.triangles.len() > 150);
    }

    #[test]
    fn invalid_input_is_refused() {
        let cube = tagged_cube(1.);
        let mut short = cube.clone();
        short.patches.pop();
        assert!(remesh(&short, &Options::uniform(0.1)).is_err());
        let mut flipped = cube.clone();
        flipped.triangles[0].swap(1, 2);
        assert!(remesh(&flipped, &Options::uniform(0.1)).is_err());
        let mut flat = cube.clone();
        let [a, b, c] = flat.triangles[0];
        flat.points[c] = std::array::from_fn(|k| (flat.points[a][k] + flat.points[b][k]) / 2.);
        assert!(validate(&flat).is_err());
        let mut repeated = cube.clone();
        repeated.triangles[0][1] = repeated.triangles[0][0];
        assert!(remesh(&repeated, &Options::uniform(0.1)).is_err());
        assert!(remesh(&cube, &Options::uniform(0.)).is_err());
        let angle = Options {
            feature_angle: 200.,
            ..Options::uniform(0.1)
        };
        assert!(remesh(&cube, &angle).is_err());
    }
}
