//! Bounding volume hierarchy for closest-point queries over triangles and segments.
use crate::{Point, dot, sub};

const LEAF_SIZE: usize = 4;

/// Part of a triangle that holds the closest point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Feature {
    Face,
    /// Edge from corner `i` to corner `(i + 1) % 3`.
    Edge(usize),
    Vertex(usize),
}

fn add_scaled(a: Point, b: Point, scale: f64) -> Point {
    std::array::from_fn(|k| a[k] + scale * b[k])
}

/// Closest point of triangle `abc` to `p`, and the feature it lies on
/// (C. Ericson, "Real-Time Collision Detection", section 5.1.5).
pub(crate) fn closest_on_triangle(p: Point, [a, b, c]: [Point; 3]) -> (Point, Feature) {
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

/// Closest point of segment `ab` to `p`.
pub(crate) fn closest_on_segment(p: Point, [a, b]: [Point; 2]) -> Point {
    let d = sub(b, a);
    let length = dot(d, d);
    if length <= 0. {
        return a;
    }
    add_scaled(a, d, (dot(sub(p, a), d) / length).clamp(0., 1.))
}

#[derive(Clone, Copy, Debug)]
struct Node {
    lo: Point,
    hi: Point,
    /// Leaf: first entry of `order`. Inner node: index of the right child; the left
    /// child follows its parent.
    first: u32,
    /// Items of a leaf; zero for an inner node.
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

/// A tree over the bounding boxes of items. The items themselves stay with the
/// caller, which measures the distance to one of them in [`Tree::closest`].
#[derive(Clone, Debug, Default)]
pub(crate) struct Tree {
    nodes: Vec<Node>,
    order: Vec<u32>,
}

impl Tree {
    /// At most `u32::MAX` items; an empty tree finds nothing.
    pub(crate) fn new(boxes: &[[Point; 2]]) -> Self {
        if boxes.is_empty() {
            return Self::default();
        }
        let centroids: Vec<Point> = boxes
            .iter()
            .map(|[lo, hi]| std::array::from_fn(|k| 0.5 * (lo[k] + hi[k])))
            .collect();
        let mut order: Vec<u32> = (0..boxes.len() as u32).collect();
        let mut nodes = Vec::with_capacity(2 * boxes.len() / LEAF_SIZE + 1);
        build(&mut nodes, &mut order, 0, boxes.len(), boxes, &centroids);
        Self { nodes, order }
    }

    /// Box of all the items, if any.
    pub(crate) fn bounds(&self) -> Option<[Point; 2]> {
        self.nodes.first().map(|node| [node.lo, node.hi])
    }

    /// Visit candidate items within a fixed reach. A blend needs every
    /// contributing segment, including those farther than the closest one.
    pub(crate) fn visit_near(&self, p: Point, reach2: f64, mut visit: impl FnMut(usize)) {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack = [0usize; 64];
        let mut top = 1;
        while top > 0 {
            top -= 1;
            let index = stack[top];
            let node = &self.nodes[index];
            if box_distance_squared(p, node.lo, node.hi) > reach2 {
                continue;
            }
            if node.count == 0 {
                stack[top] = node.first as usize;
                stack[top + 1] = index + 1;
                top += 2;
            } else {
                let first = node.first as usize;
                for &item in &self.order[first..first + node.count as usize] {
                    visit(item as usize);
                }
            }
        }
    }

    /// The item nearest to `p`, its squared distance and what `measure(item)`
    /// returned with that distance (the closest point, say). `None` when the tree
    /// is empty.
    pub(crate) fn closest<T>(
        &self,
        p: Point,
        mut measure: impl FnMut(usize) -> (f64, T),
    ) -> Option<(usize, f64, T)> {
        if self.nodes.is_empty() {
            return None;
        }
        let mut best = f64::INFINITY;
        let mut found = None;
        // A balanced tree over fewer than 2^32 items is at most 32 levels deep, and
        // the stack holds at most one sibling per level.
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
                for &item in &self.order[first..first + node.count as usize] {
                    let (squared, payload) = measure(item as usize);
                    if squared < best {
                        best = squared;
                        found = Some((item as usize, squared, payload));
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
        found
    }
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
    for &item in &order[start..end] {
        let [a, b] = boxes[item as usize];
        let c = centroids[item as usize];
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

/// Bounding box of a few points.
pub(crate) fn bounding_box<const N: usize>(points: [Point; N]) -> [Point; 2] {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    [lo, hi]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closest_item_matches_brute_force() {
        let mut s: u64 = 7;
        let mut random = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let segments: Vec<[Point; 2]> = (0..300)
            .map(|_| {
                let a = [random(), random(), random()];
                [a, [a[0] + 0.05 * random(), a[1], a[2] + 0.05 * random()]]
            })
            .collect();
        let boxes: Vec<[Point; 2]> = segments
            .iter()
            .map(|&[a, b]| bounding_box([a, b]))
            .collect();
        let tree = Tree::new(&boxes);
        let measure = |p: Point, i: usize| {
            let q = closest_on_segment(p, segments[i]);
            let d = sub(p, q);
            (dot(d, d), q)
        };
        for _ in 0..200 {
            let p = [random(), random(), random()];
            let (_, found, _) = tree.closest(p, |i| measure(p, i)).unwrap();
            let brute = (0..segments.len())
                .map(|i| measure(p, i).0)
                .fold(f64::INFINITY, f64::min);
            assert_eq!(found, brute);
        }
        assert!(
            Tree::new(&[])
                .closest::<()>([0.; 3], |_| unreachable!())
                .is_none()
        );
    }
}
