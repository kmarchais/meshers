//! Improve a prism cap with its sampled CAD boundary held fixed.

use super::Section;

type Triangle = [usize; 3];
type Xy = [f64; 2];

// Signed double area and half the sum of squared edge lengths.
fn shape([p, a, b]: [Xy; 3]) -> (f64, f64) {
    let (x, y) = (a[0] - p[0], a[1] - p[1]);
    let (u, v) = (b[0] - p[0], b[1] - p[1]);
    (x * v - y * u, x * x + y * y + u * u + v * v - x * u - y * v)
}

// The inverse MMG mean ratio raised to an even power weights the lower tail.
fn distortion(det: f64, sum: f64) -> f64 {
    (sum / (3_f64.sqrt() * det)).powi(8)
}

fn opposite([a, b, c]: Triangle, node: usize) -> [usize; 2] {
    if node == a {
        [b, c]
    } else if node == b {
        [c, a]
    } else {
        [a, b]
    }
}

struct Optimizer<'a> {
    section: &'a mut Section,
    incident: Vec<Vec<usize>>,
    fixed: Vec<bool>,
    winding: f64,
    max_cost: f64,
    max_area: f64,
}

impl Optimizer<'_> {
    // Trial flips may relax beyond the original area and quality limits.
    // Accepted patches and individual smoothing steps respect both limits.
    fn cost(&self, tri: Triangle, bounded: bool) -> f64 {
        let (det, sum) = shape(tri.map(|i| self.section.xy[i]));
        let area = self.winding * det;
        if area <= 0. {
            return f64::INFINITY;
        }
        let cost = distortion(area, sum);
        if bounded && (cost > self.max_cost || area > self.max_area) {
            f64::INFINITY
        } else {
            cost
        }
    }

    fn ring_cost(&self, faces: &[usize], bounded: bool) -> f64 {
        faces
            .iter()
            .map(|&f| self.cost(self.section.triangles[f], bounded))
            .sum()
    }

    fn smooth(&mut self, node: usize, bounded: bool) -> bool {
        if self.fixed[node] {
            return false;
        }
        let star = &self.incident[node];
        let at = self.section.xy[node];
        let mut descent = [0., 0.];
        let mut scale = 0.;
        let mut before = 0.;
        for &face in star {
            let [a, b] = opposite(self.section.triangles[face], node).map(|i| self.section.xy[i]);
            let (det, sum) = shape([at, a, b]);
            let cost = distortion(det, sum);
            before += cost;
            // Accumulate the negative gradient, omitting its common factor of eight.
            let normal = [a[1] - b[1], b[0] - a[0]];
            for d in 0..2 {
                descent[d] += cost * (normal[d] / det + ((a[d] - at[d]) + (b[d] - at[d])) / sum);
            }
            scale += cost * (2. / sum + (normal[0] / det).powi(2) + (normal[1] / det).powi(2));
        }
        if scale <= 0. || !scale.is_finite() {
            return false;
        }
        let dx = descent[0] / scale;
        let dy = descent[1] / scale;
        if dx == 0. && dy == 0. {
            return false;
        }
        for step in [1., 0.5, 0.25, 0.125] {
            self.section.xy[node] = [at[0] + step * dx, at[1] + step * dy];
            let after = self.ring_cost(star, bounded);
            if after < before {
                return before - after > 1e-10 * before;
            }
        }
        self.section.xy[node] = at;
        false
    }

    fn replace(&mut self, face: usize, triangle: Triangle) {
        for node in self.section.triangles[face] {
            let star = &mut self.incident[node];
            star.swap_remove(star.iter().position(|&i| i == face).unwrap());
        }
        self.section.triangles[face] = triangle;
        for node in triangle {
            self.incident[node].push(face);
        }
    }

    fn try_flip(&mut self, f: usize, g: usize, nodes: [usize; 4]) -> bool {
        let [a, b, c, d] = nodes;
        let new = [[c, d, b], [d, c, a]];
        // Both windings must survive the change of diagonal in this quadrilateral.
        if new.iter().any(|&tri| !self.cost(tri, false).is_finite()) {
            return false;
        }

        let mut affected: Vec<_> = nodes
            .iter()
            .flat_map(|&i| self.incident[i].iter().copied())
            .collect();
        affected.sort_unstable();
        affected.dedup();
        let before = self.ring_cost(&affected, false);
        let old_xy = nodes.map(|i| self.section.xy[i]);
        let old = [self.section.triangles[f], self.section.triangles[g]];
        self.replace(f, new[0]);
        self.replace(g, new[1]);
        // A better diagonal can initially have worse shapes at the old coordinates.
        for _ in 0..6 {
            for i in nodes {
                self.smooth(i, false);
            }
        }
        if self.ring_cost(&affected, true) < before * 0.999 {
            return true;
        }

        for (i, p) in nodes.into_iter().zip(old_xy) {
            self.section.xy[i] = p;
        }
        self.replace(f, old[0]);
        self.replace(g, old[1]);
        false
    }

    fn smooth_all(&mut self, passes: usize) {
        for _ in 0..passes {
            let mut moved = false;
            for i in 0..self.incident.len() {
                moved |= self.smooth(i, true);
            }
            if !moved {
                break;
            }
        }
    }

    fn flip_pass(&mut self) -> bool {
        let mut changed = false;
        for f in 0..self.section.triangles.len() {
            let triangle = self.section.triangles[f];
            let cf = self.cost(triangle, false);
            for c in triangle {
                let [a, b] = opposite(triangle, c);
                // Only an interior edge has a second incident triangle.
                let adjacent = self.incident[a]
                    .iter()
                    .copied()
                    .find(|&g| g > f && self.section.triangles[g].contains(&b));
                if let Some(g) = adjacent {
                    // Both triangles already nearly equilateral (q > 0.985): skip expensive trial flip.
                    if cf < 1.13 && self.cost(self.section.triangles[g], false) < 1.13 {
                        continue;
                    }
                    let d = opposite(self.section.triangles[g], b)[1];
                    if self.try_flip(f, g, [a, b, c, d]) {
                        changed = true;
                        break;
                    }
                }
            }
        }
        changed
    }
}

pub(super) fn improve(section: &mut Section, flip_edges: bool) {
    let mut fixed = vec![false; section.xy.len()];
    for &(a, b, _) in &section.sides {
        fixed[a] = true;
        fixed[b] = true;
    }
    let mut incident = vec![Vec::new(); section.xy.len()];
    for (f, tri) in section.triangles.iter().enumerate() {
        for &i in tri {
            incident[i].push(f);
        }
    }
    let Some(first) = section.triangles.first() else {
        return;
    };
    let winding = shape(first.map(|i| section.xy[i])).0.signum();
    let mut mesh = Optimizer {
        section,
        incident,
        fixed,
        winding,
        max_cost: 0.,
        max_area: 0.,
    };
    for &tri in &mesh.section.triangles {
        let cost = mesh.cost(tri, false);
        if !cost.is_finite() {
            return;
        }
        mesh.max_cost = mesh.max_cost.max(cost);
        mesh.max_area = mesh
            .max_area
            .max(shape(tri.map(|i| mesh.section.xy[i])).0.abs());
    }
    if flip_edges {
        for _ in 0..8 {
            mesh.smooth_all(8);
            if !mesh.flip_pass() {
                break;
            }
        }
    }
    mesh.smooth_all(16);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    // Evaluate the reported MMG quality independently from the optimizer's cost.
    fn measures(section: &Section, winding: f64) -> (f64, f64, f64) {
        let mut min_quality = 1_f64;
        let mut max_area = 0_f64;
        let mut total_area = 0.;
        let mut edge_count = BTreeMap::new();
        for tri in &section.triangles {
            let edges: [Xy; 3] = std::array::from_fn(|k| {
                let (i, j) = (tri[k], tri[(k + 1) % 3]);
                *edge_count.entry((i, j)).or_insert(0_u32) += 1;
                std::array::from_fn(|d| section.xy[j][d] - section.xy[i][d])
            });
            let area = winding * (edges[0][0] * edges[1][1] - edges[0][1] * edges[1][0]);
            assert!(area > 0.);
            let q = 2. * 3_f64.sqrt() * area / edges.iter().flatten().map(|x| x * x).sum::<f64>();
            min_quality = min_quality.min(q);
            max_area = max_area.max(area);
            total_area += area;
        }
        // Each labeled side occurs once in its original direction. Interior edges pair.
        for &(a, b, _) in &section.sides {
            assert_eq!(edge_count.remove(&(a, b)), Some(1));
            assert!(!edge_count.contains_key(&(b, a)));
        }
        for (&(a, b), &count) in &edge_count {
            assert_eq!(count, 1);
            assert_eq!(edge_count.get(&(b, a)), Some(&1));
        }
        (min_quality, max_area, total_area)
    }

    #[test]
    fn relaxation_preserves_sampled_hole_edges_and_both_windings() {
        let xy = vec![
            [0., 0.],
            [2., 0.],
            [4., 0.],
            [6., 0.],
            [8., 0.],
            [8., 2.],
            [8., 4.],
            [8., 6.],
            [6., 6.],
            [4., 6.],
            [2., 6.],
            [0., 6.],
            [0., 4.],
            [0., 2.],
            [3., 2.],
            [3., 3.],
            [4., 3.],
            [4., 2.],
        ];
        let segments: Vec<_> = (0..14)
            .map(|i| [i, (i + 1) % 14])
            .chain((0..4).map(|i| [14 + i, 14 + (i + 1) % 4]))
            .collect();
        for reverse in [false, true] {
            let mut section = super::super::triangulate(
                xy.clone(),
                segments.clone(),
                (0..18).collect(),
                1.,
                1000,
                reverse,
                false,
                None,
                None,
            )
            .unwrap();
            let winding = if reverse { -1. } else { 1. };
            let before = measures(&section, winding);
            let xy_before = section.xy.clone();
            let sides = section.sides.clone();
            let face_count = section.triangles.len();
            improve(&mut section, true);
            let after = measures(&section, winding);
            assert_eq!(section.triangles.len(), face_count);
            assert_eq!(section.xy.len(), xy_before.len());
            assert_ne!(section.xy, xy_before);
            assert_eq!(section.sides, sides);
            for (a, b, _) in sides {
                for i in [a, b] {
                    assert_eq!(
                        section.xy[i].map(f64::to_bits),
                        xy_before[i].map(f64::to_bits)
                    );
                }
            }
            assert!(after.0 > before.0);
            assert!(after.1 <= before.1 + 1e-12);
            assert!((after.2 - before.2).abs() < 1e-11);
        }
    }

    #[test]
    fn cap_relaxation_is_independent_of_length_units() {
        for side in [1., 1e-12] {
            let mut section = Section {
                xy: vec![
                    [0., 0.],
                    [side, 0.],
                    [side, side],
                    [0., side],
                    [0.25 * side, 0.5 * side],
                ],
                triangles: vec![[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]],
                sides: vec![(0, 1, 1), (1, 2, 2), (2, 3, 3), (3, 0, 4)],
            };
            improve(&mut section, false);
            assert!(measures(&section, 1.).0 > 0.86);
        }
    }

    #[test]
    fn flips_only_the_convex_diagonal() {
        for (xy, convex) in [
            (vec![[0., 0.], [2., 0.], [2., 1.], [0., 0.4]], true),
            (vec![[0., 0.], [4., 0.], [1., 0.2], [0., 3.]], false),
        ] {
            let mut section = Section {
                xy,
                triangles: vec![[0, 1, 2], [0, 2, 3]],
                sides: vec![(0, 1, 1), (1, 2, 2), (2, 3, 3), (3, 0, 4)],
            };
            let before = measures(&section, 1.);
            improve(&mut section, true);
            let after = measures(&section, 1.);
            assert_eq!(
                section
                    .triangles
                    .iter()
                    .all(|tri| tri.contains(&1) && tri.contains(&3)),
                convex
            );
            assert_eq!(after.0 > before.0, convex);
        }
    }
}
