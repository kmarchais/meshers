//! Signed distance to a closed triangle surface.
//!
//! The unsigned distance is exact: a bounding volume hierarchy finds the closest
//! point over all triangles. The sign comes from the angle-weighted pseudo-normal
//! of the closest feature (face, edge or vertex), following J. A. Baerentzen and
//! H. Aanaes, "Signed distance computation using the angle weighted pseudonormal",
//! IEEE Transactions on Visualization and Computer Graphics 11(3), 2005.
use crate::{MeshingError, Point, cross, dot, implicit::ScalarField, norm, sub};
use std::collections::HashMap;

const LEAF_SIZE: usize = 4;

fn invalid(message: impl Into<String>) -> MeshingError {
    MeshingError::InvalidOptions(message.into())
}

fn unit(a: Point) -> Point {
    let length = norm(a);
    if length > 0. {
        a.map(|v| v / length)
    } else {
        a
    }
}

fn add_scaled(a: Point, b: Point, scale: f64) -> Point {
    std::array::from_fn(|k| a[k] + scale * b[k])
}

/// Part of a triangle that holds the closest point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Feature {
    Face,
    /// Edge from corner `i` to corner `(i + 1) % 3`.
    Edge(usize),
    Vertex(usize),
}

/// Closest point of triangle `abc` to `p`, and the feature it lies on
/// (C. Ericson, "Real-Time Collision Detection", section 5.1.5).
fn closest_on_triangle(p: Point, [a, b, c]: [Point; 3]) -> (Point, Feature) {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0. && d2 <= 0. {
        return (a, Feature::Vertex(0));
    }
    let bp = sub(p, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0. && d4 <= d3 {
        return (b, Feature::Vertex(1));
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0. && d1 >= 0. && d3 <= 0. {
        return (add_scaled(a, ab, d1 / (d1 - d3)), Feature::Edge(0));
    }
    let cp = sub(p, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0. && d5 <= d6 {
        return (c, Feature::Vertex(2));
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0. && d2 >= 0. && d6 <= 0. {
        return (add_scaled(a, ac, d2 / (d2 - d6)), Feature::Edge(2));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0. && d4 - d3 >= 0. && d5 - d6 >= 0. {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return (add_scaled(b, sub(c, b), w), Feature::Edge(1));
    }
    let scale = 1. / (va + vb + vc);
    let inside = add_scaled(add_scaled(a, ab, vb * scale), ac, vc * scale);
    (inside, Feature::Face)
}

#[derive(Clone, Copy, Debug)]
struct Node {
    lo: Point,
    hi: Point,
    /// Leaf: first entry of `order`. Inner node: index of the right child; the left
    /// child follows its parent.
    first: u32,
    /// Triangles of a leaf; zero for an inner node.
    count: u32,
}

fn box_distance_squared(p: Point, lo: Point, hi: Point) -> f64 {
    (0..3)
        .map(|k| {
            let d = (lo[k] - p[k]).max(p[k] - hi[k]).max(0.);
            d * d
        })
        .sum()
}

/// Median split on the longest axis of the centroids, so the tree is balanced.
fn build(
    nodes: &mut Vec<Node>,
    order: &mut [u32],
    start: usize,
    end: usize,
    boxes: &[[Point; 2]],
    centroids: &[Point],
) -> usize {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut centroid_lo = [f64::INFINITY; 3];
    let mut centroid_hi = [f64::NEG_INFINITY; 3];
    for &triangle in &order[start..end] {
        let [a, b] = boxes[triangle as usize];
        let c = centroids[triangle as usize];
        for k in 0..3 {
            lo[k] = lo[k].min(a[k]);
            hi[k] = hi[k].max(b[k]);
            centroid_lo[k] = centroid_lo[k].min(c[k]);
            centroid_hi[k] = centroid_hi[k].max(c[k]);
        }
    }
    let index = nodes.len();
    nodes.push(Node {
        lo,
        hi,
        first: start as u32,
        count: (end - start) as u32,
    });
    if end - start > LEAF_SIZE {
        let axis = (0..3)
            .max_by(|&i, &j| {
                (centroid_hi[i] - centroid_lo[i]).total_cmp(&(centroid_hi[j] - centroid_lo[j]))
            })
            .unwrap_or(0);
        let middle = (start + end) / 2;
        order[start..end].select_nth_unstable_by(middle - start, |&i, &j| {
            centroids[i as usize][axis].total_cmp(&centroids[j as usize][axis])
        });
        build(nodes, order, start, middle, boxes, centroids);
        let right = build(nodes, order, middle, end, boxes, centroids);
        nodes[index].first = right as u32;
        nodes[index].count = 0;
    }
    index
}

/// Signed distance to a closed, consistently oriented triangle surface: negative
/// inside, with outward normals given by counter-clockwise triangles.
///
/// The surface may have several shells. The gradient is the unit direction away
/// from the closest point, signed like the distance; on the surface it is the
/// pseudo-normal of the closest feature.
///
/// A triangle without usable area is dropped: one whose twice area is at most
/// `1e-14` times its squared longest edge, that is whose height is at most `1e-14`
/// times that edge. The pseudo-normals of its edges and corners then miss its
/// share, as the fans around them are incomplete. Where the closest feature of a
/// point is one of those edges or corners, the sign can be wrong. Collapse such
/// slivers before building the field when the sign near them matters.
#[derive(Clone, Debug)]
pub struct TriangleDistance {
    points: Vec<Point>,
    /// Triangles with area, in input order.
    triangles: Vec<[usize; 3]>,
    normals: Vec<Point>,
    /// Pseudo-normals of the edges `(i, i + 1)` of each triangle.
    edge_normals: Vec<[Point; 3]>,
    /// Angle-weighted pseudo-normals of the vertices.
    vertex_normals: Vec<Point>,
    nodes: Vec<Node>,
    order: Vec<u32>,
    /// Below this distance the direction to the closest point is rounding noise.
    resolution: f64,
}

impl TriangleDistance {
    /// Checks that the indices are in range, the coordinates finite, at least one
    /// triangle has area, and every edge is used as often in one direction as in
    /// the other (a closed, consistently oriented surface). Coincident vertices
    /// must already be merged.
    pub fn new(points: Vec<Point>, triangles: &[[usize; 3]]) -> Result<Self, MeshingError> {
        if points.iter().flatten().any(|v| !v.is_finite()) {
            return Err(invalid("surface points must be finite"));
        }
        if triangles.iter().flatten().any(|&v| v >= points.len()) {
            return Err(invalid("triangle index out of range"));
        }
        if u32::try_from(triangles.len()).is_err() {
            return Err(invalid("too many triangles"));
        }
        // Every undirected edge must be used equally often in both directions.
        let mut balance: HashMap<[usize; 2], i64> = HashMap::with_capacity(2 * triangles.len());
        for triangle in triangles {
            for i in 0..3 {
                let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
                if a != b {
                    *balance.entry([a.min(b), a.max(b)]).or_insert(0) += if a < b { 1 } else { -1 };
                }
            }
        }
        if balance.values().any(|&count| count != 0) {
            return Err(invalid(
                "the surface must be closed and consistently oriented, with coincident vertices merged",
            ));
        }
        let mut kept = Vec::new();
        let mut normals = Vec::new();
        for &triangle in triangles {
            let [a, b, c] = triangle.map(|v| points[v]);
            let normal = cross(sub(b, a), sub(c, a));
            let longest = norm(sub(b, a)).max(norm(sub(c, a))).max(norm(sub(c, b)));
            let area = norm(normal);
            // Twice the area against the squared longest edge: a sliver below
            // rounding has no usable normal.
            if area.is_finite() && area > 1e-14 * longest * longest {
                kept.push(triangle);
                normals.push(normal.map(|v| v / area));
            }
        }
        if kept.is_empty() {
            return Err(invalid("the surface has no triangle with area"));
        }
        let mut vertex_normals = vec![[0.; 3]; points.len()];
        let mut edge_sums: HashMap<[usize; 2], Point> = HashMap::with_capacity(2 * kept.len());
        for (triangle, &normal) in kept.iter().zip(&normals) {
            for i in 0..3 {
                let (v, next, previous) =
                    (triangle[i], triangle[(i + 1) % 3], triangle[(i + 2) % 3]);
                let to_next = unit(sub(points[next], points[v]));
                let to_previous = unit(sub(points[previous], points[v]));
                let angle = norm(cross(to_next, to_previous)).atan2(dot(to_next, to_previous));
                vertex_normals[v] = add_scaled(vertex_normals[v], normal, angle);
                let sum = edge_sums
                    .entry([v.min(next), v.max(next)])
                    .or_insert([0.; 3]);
                *sum = add_scaled(*sum, normal, 1.);
            }
        }
        let edge_normals: Vec<[Point; 3]> = kept
            .iter()
            .map(|triangle| {
                std::array::from_fn(|i| {
                    let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
                    edge_sums[&[a.min(b), a.max(b)]]
                })
            })
            .collect();
        let boxes: Vec<[Point; 2]> = kept
            .iter()
            .map(|triangle| {
                let [a, b, c] = triangle.map(|v| points[v]);
                [
                    std::array::from_fn(|k| a[k].min(b[k]).min(c[k])),
                    std::array::from_fn(|k| a[k].max(b[k]).max(c[k])),
                ]
            })
            .collect();
        let centroids: Vec<Point> = boxes
            .iter()
            .map(|[lo, hi]| std::array::from_fn(|k| 0.5 * (lo[k] + hi[k])))
            .collect();
        let mut order: Vec<u32> = (0..kept.len() as u32).collect();
        let mut nodes = Vec::with_capacity(2 * kept.len() / LEAF_SIZE + 1);
        build(&mut nodes, &mut order, 0, kept.len(), &boxes, &centroids);
        let resolution = 1e-12 * norm(sub(nodes[0].hi, nodes[0].lo));
        Ok(Self {
            points,
            triangles: kept,
            normals,
            edge_normals,
            vertex_normals,
            nodes,
            order,
            resolution,
        })
    }

    /// Number of triangles with area.
    #[cfg(test)]
    pub(crate) fn triangle_count(&self) -> usize {
        self.triangles.len()
    }

    /// Bounding box of the surface.
    pub fn bounds(&self) -> [Point; 2] {
        [self.nodes[0].lo, self.nodes[0].hi]
    }

    /// Squared distance, closest point and pseudo-normal of the closest feature.
    fn closest(&self, p: Point) -> (f64, Point, Point) {
        let mut best = f64::INFINITY;
        let mut found = (p, 0usize, Feature::Face);
        // A balanced tree over fewer than 2^32 triangles is at most 32 levels deep,
        // and the stack holds at most one sibling per level.
        let mut stack = [0usize; 64];
        let mut top = 1;
        while top > 0 {
            top -= 1;
            let index = stack[top];
            let node = &self.nodes[index];
            if box_distance_squared(p, node.lo, node.hi) >= best {
                continue;
            }
            if node.count > 0 {
                let first = node.first as usize;
                for &triangle in &self.order[first..first + node.count as usize] {
                    let triangle = triangle as usize;
                    let corners = self.triangles[triangle].map(|v| self.points[v]);
                    let (q, feature) = closest_on_triangle(p, corners);
                    let d = sub(p, q);
                    let squared = dot(d, d);
                    if squared < best {
                        best = squared;
                        found = (q, triangle, feature);
                    }
                }
            } else {
                let (left, right) = (index + 1, node.first as usize);
                let near_left = box_distance_squared(p, self.nodes[left].lo, self.nodes[left].hi);
                let near_right =
                    box_distance_squared(p, self.nodes[right].lo, self.nodes[right].hi);
                // The nearer child is visited first, so the other is often pruned.
                let (near, far) = if near_left <= near_right {
                    (left, right)
                } else {
                    (right, left)
                };
                stack[top] = far;
                stack[top + 1] = near;
                top += 2;
            }
        }
        let (q, triangle, feature) = found;
        let normal = match feature {
            Feature::Face => self.normals[triangle],
            Feature::Edge(i) => self.edge_normals[triangle][i],
            Feature::Vertex(i) => self.vertex_normals[self.triangles[triangle][i]],
        };
        (best, q, normal)
    }

    /// Signed distance and its gradient.
    fn evaluate(&self, p: Point) -> (f64, Point) {
        if p.iter().any(|v| v.is_nan()) {
            return (f64::NAN, [f64::NAN; 3]);
        }
        let (squared, q, normal) = self.closest(p);
        let distance = squared.sqrt();
        let d = sub(p, q);
        let sign = if dot(d, normal) < 0. { -1. } else { 1. };
        let gradient = if distance > self.resolution {
            d.map(|v| sign * v / distance)
        } else {
            unit(normal)
        };
        (sign * distance, gradient)
    }

    /// Distance to the surface without its sign.
    #[cfg(test)]
    pub(crate) fn unsigned_distance(&self, point: Point) -> f64 {
        if point.iter().any(|v| v.is_nan()) {
            return f64::NAN;
        }
        self.closest(point).0.sqrt()
    }
}

impl ScalarField for TriangleDistance {
    fn value(&self, point: Point) -> f64 {
        self.evaluate(point).0
    }
    fn gradients(&self, points: &[Point]) -> Vec<Option<Point>> {
        points
            .iter()
            .map(|&point| Some(self.evaluate(point).1))
            .collect()
    }
    fn values(&self, points: &[Point]) -> Vec<f64> {
        points.iter().map(|&point| self.evaluate(point).0).collect()
    }
    fn gradient(&self, point: Point) -> Option<Point> {
        Some(self.evaluate(point).1)
    }
    fn value_and_gradient(&self, point: Point) -> (f64, Option<Point>) {
        let (value, gradient) = self.evaluate(point);
        (value, Some(gradient))
    }
    fn values_and_gradients(&self, points: &[Point]) -> (Vec<f64>, Vec<Option<Point>>) {
        points
            .iter()
            .map(|&point| {
                let (value, gradient) = self.evaluate(point);
                (value, Some(gradient))
            })
            .unzip()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cube() -> (Vec<Point>, Vec<[usize; 3]>) {
        let points = vec![
            [-1., -1., -1.],
            [1., -1., -1.],
            [1., 1., -1.],
            [-1., 1., -1.],
            [-1., -1., 1.],
            [1., -1., 1.],
            [1., 1., 1.],
            [-1., 1., 1.],
        ];
        // Outward quads, each split along its first diagonal.
        let quads = [
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [3, 7, 6, 2],
            [0, 4, 7, 3],
            [1, 2, 6, 5],
        ];
        let triangles = quads
            .iter()
            .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
            .collect();
        (points, triangles)
    }

    /// Unit icosphere after `levels` subdivisions, outward oriented.
    fn icosphere(levels: usize) -> (Vec<Point>, Vec<[usize; 3]>) {
        let t = (1. + 5f64.sqrt()) / 2.;
        let mut points: Vec<Point> = vec![
            [-1., t, 0.],
            [1., t, 0.],
            [-1., -t, 0.],
            [1., -t, 0.],
            [0., -1., t],
            [0., 1., t],
            [0., -1., -t],
            [0., 1., -t],
            [t, 0., -1.],
            [t, 0., 1.],
            [-t, 0., -1.],
            [-t, 0., 1.],
        ]
        .into_iter()
        .map(unit)
        .collect();
        let mut triangles: Vec<[usize; 3]> = vec![
            [0, 11, 5],
            [0, 5, 1],
            [0, 1, 7],
            [0, 7, 10],
            [0, 10, 11],
            [1, 5, 9],
            [5, 11, 4],
            [11, 10, 2],
            [10, 7, 6],
            [7, 1, 8],
            [3, 9, 4],
            [3, 4, 2],
            [3, 2, 6],
            [3, 6, 8],
            [3, 8, 9],
            [4, 9, 5],
            [2, 4, 11],
            [6, 2, 10],
            [8, 6, 7],
            [9, 8, 1],
        ];
        for triangle in &mut triangles {
            let [a, b, c] = triangle.map(|v| points[v]);
            if dot(cross(sub(b, a), sub(c, a)), a) < 0. {
                triangle.swap(1, 2);
            }
        }
        for _ in 0..levels {
            let mut middles: HashMap<[usize; 2], usize> = HashMap::new();
            let mut next = Vec::with_capacity(4 * triangles.len());
            for triangle in &triangles {
                let middle: [usize; 3] = std::array::from_fn(|i| {
                    let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
                    *middles.entry([a.min(b), a.max(b)]).or_insert_with(|| {
                        points.push(unit(add_scaled(points[a], points[b], 1.)));
                        points.len() - 1
                    })
                });
                next.push([triangle[0], middle[0], middle[2]]);
                next.push([triangle[1], middle[1], middle[0]]);
                next.push([triangle[2], middle[2], middle[1]]);
                next.push(middle);
            }
            triangles = next;
        }
        (points, triangles)
    }

    /// Unsigned distance over every triangle, without the hierarchy.
    fn brute_force(points: &[Point], triangles: &[[usize; 3]], p: Point) -> f64 {
        triangles
            .iter()
            .map(|triangle| {
                let (q, _) = closest_on_triangle(p, triangle.map(|v| points[v]));
                norm(sub(p, q))
            })
            .fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn closest_point_reports_its_feature() {
        let triangle = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
        let cases = [
            ([0.25, 0.25, 1.], [0.25, 0.25, 0.], Feature::Face),
            ([0.5, -1., 0.], [0.5, 0., 0.], Feature::Edge(0)),
            ([1., 1., 0.], [0.5, 0.5, 0.], Feature::Edge(1)),
            ([-1., 0.5, 0.], [0., 0.5, 0.], Feature::Edge(2)),
            ([-1., -1., 0.], [0., 0., 0.], Feature::Vertex(0)),
            ([2., -0.5, 0.], [1., 0., 0.], Feature::Vertex(1)),
            ([-0.5, 2., 3.], [0., 1., 0.], Feature::Vertex(2)),
        ];
        for (p, expected, feature) in cases {
            let (q, found) = closest_on_triangle(p, triangle);
            assert_eq!(found, feature, "at {p:?}");
            assert!(norm(sub(q, expected)) < 1e-15, "{q:?} at {p:?}");
        }
    }

    #[test]
    fn cube_distance_is_exact_inside_and_outside() {
        let (points, triangles) = cube();
        let field = TriangleDistance::new(points, &triangles).unwrap();
        assert_eq!(field.triangle_count(), 12);
        assert_eq!(field.bounds(), [[-1.; 3], [1.; 3]]);
        let cases = [
            ([0., 0., 0.], -1.),
            ([0.5, 0., 0.], -0.5),
            ([0.9, 0.5, 0.25], -0.1),
            // Inside, closest to an edge and to a corner.
            ([0.75, 0.75, 0.], -0.25),
            ([0.75, 0.75, 0.75], -0.25),
            // Outside, off a face, an edge and a corner.
            ([3., 0.25, -0.5], 2.),
            ([4., 5., 0.5], 5.),
            ([3., 3., -2.], 3.),
            ([-2., -3., -3.], 3.),
            // On the surface.
            ([1., 0.25, 0.5], 0.),
        ];
        for (p, expected) in cases {
            let value = field.value(p);
            assert!((value - expected).abs() < 1e-14, "{value} at {p:?}");
        }
        // Away from the surface the gradient points away from the closest point.
        assert_eq!(field.gradient([3., 0.25, -0.5]), Some([1., 0., 0.]));
        assert_eq!(field.gradient([4., 5., 0.5]), Some([0.6, 0.8, 0.]));
        assert_eq!(field.gradient([0.5, 0., 0.]), Some([1., 0., 0.]));
        // On a face it is the outward normal.
        assert_eq!(field.gradient([1., 0.25, 0.5]), Some([1., 0., 0.]));
        let (values, gradients) = field.values_and_gradients(&[[0.; 3], [3., 0.25, -0.5]]);
        assert_eq!(values, vec![-1., 2.]);
        assert_eq!(gradients[1], Some([1., 0., 0.]));
        assert_eq!(field.values(&[[3., 0.25, -0.5]]), vec![2.]);
        assert!(field.value([f64::NAN, 0., 0.]).is_nan());
    }

    #[test]
    fn icosphere_distance_matches_brute_force_and_the_sphere() {
        let (points, triangles) = icosphere(2);
        assert_eq!(triangles.len(), 320);
        let field = TriangleDistance::new(points.clone(), &triangles).unwrap();
        let mut state = 0x1234_5678_9ABC_DEF0_u64;
        let mut unit_random = move || {
            // SplitMix64.
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            (z >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..3000 {
            let p: Point = std::array::from_fn(|_| 3. * unit_random() - 1.5);
            let value = field.value(p);
            let exact = brute_force(&points, &triangles, p);
            assert!((value.abs() - exact).abs() < 1e-13, "{value} vs {exact}");
            assert_eq!(field.unsigned_distance(p), value.abs());
            // The polyhedron is inscribed in the unit sphere: its faces lie at most
            // one chord sag inside, about 0.02 after two subdivisions.
            let sphere = norm(p) - 1.;
            assert!(
                value >= sphere - 1e-12 && value <= sphere + 0.03,
                "{value} vs {sphere}"
            );
            if sphere.abs() > 0.05 {
                assert_eq!(value < 0., sphere < 0., "sign at {p:?}");
            }
            if value.abs() > 0.05 {
                let gradient = field.gradient(p).unwrap();
                assert!((norm(gradient) - 1.).abs() < 1e-12);
                // Roughly radial, as for the sphere. Near the centre the closest
                // face is not the one the point looks at.
                if norm(p) > 0.5 {
                    assert!(dot(gradient, unit(p)) > 0.9, "{gradient:?} at {p:?}");
                }
            }
        }
    }

    #[test]
    fn invalid_surfaces_are_rejected() {
        let (points, triangles) = cube();
        // Out of range, open, inconsistent orientation, nonfinite, no area.
        assert!(TriangleDistance::new(points.clone(), &[[0, 1, 8]]).is_err());
        assert!(TriangleDistance::new(points.clone(), &triangles[..11]).is_err());
        let mut flipped = triangles.clone();
        flipped[0].swap(1, 2);
        assert!(TriangleDistance::new(points.clone(), &flipped).is_err());
        let mut nonfinite = points.clone();
        nonfinite[0][0] = f64::INFINITY;
        assert!(TriangleDistance::new(nonfinite, &triangles).is_err());
        assert!(TriangleDistance::new(points.clone(), &[]).is_err());
        assert!(TriangleDistance::new(points.clone(), &[[0, 0, 1], [1, 1, 0]]).is_err());
        // Triangles without area are dropped from a valid surface.
        let mut padded = triangles.clone();
        padded.push([0, 0, 1]);
        let field = TriangleDistance::new(points, &padded).unwrap();
        assert_eq!(field.triangle_count(), 12);
    }
}
