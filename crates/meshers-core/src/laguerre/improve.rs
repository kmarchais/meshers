//! Short-edge contractions restricted to the same material and boundary strata.
use super::{Partition, invalid};
use crate::{MeshingError, Point, cross, determinant, dot, norm, quality, sub};

fn stars<const N: usize>(cells: &[[usize; N]], count: usize) -> Vec<Vec<usize>> {
    let mut result = vec![vec![]; count];
    for (i, cell) in cells.iter().enumerate() {
        for &v in cell {
            result[v].push(i);
        }
    }
    result
}

// The common part of any two simplices in the vertex links must belong
// to the edge link. Check both the full complex and each labelled patch.
fn link<const N: usize>(
    cells: &[[usize; N]],
    incident: &[Vec<usize>],
    label: impl Fn(usize) -> u32,
    u: usize,
    v: usize,
) -> bool {
    let edge: Vec<_> = incident[u]
        .iter()
        .copied()
        .filter(|&i| cells[i].contains(&v))
        .collect();
    for &a in &incident[u] {
        if !edge.iter().any(|&i| label(i) == label(a)) {
            return false;
        }
        if cells[a].contains(&v) {
            continue;
        }
        for &b in &incident[v] {
            if cells[b].contains(&u) {
                continue;
            }
            if !edge.iter().any(|&i| {
                (label(a) != label(b) || label(a) == label(i))
                    && cells[a]
                        .iter()
                        .all(|x| !cells[b].contains(x) || cells[i].contains(x))
            }) {
                return false;
            }
        }
    }
    true
}

fn normal([a, b, c]: [Point; 3]) -> Point {
    cross(sub(b, a), sub(c, a))
}

fn passes(mesh: &Partition, cells: &[usize], faces: &[usize], u: usize, v: usize) -> bool {
    let replace = |i| mesh.points[if i == u { v } else { i }];
    let mut before = f64::INFINITY;
    let mut after = f64::INFINITY;
    for &i in cells {
        let t = mesh.tetrahedra[i];
        before = before.min(quality(t.map(|j| mesh.points[j])));
        if !t.contains(&v) {
            let p = t.map(replace);
            if determinant(p) <= 0. {
                return false;
            }
            after = after.min(quality(p));
        }
    }
    if after <= before || !after.is_finite() {
        return false;
    }
    for &i in faces {
        let f = mesh.surface[i];
        if !f.contains(&v) {
            let a = normal(f.map(|j| mesh.points[j]));
            let b = normal(f.map(replace));
            if dot(a, b) <= 0. {
                return false;
            }
        }
    }
    true
}

fn remap<const N: usize, T: Copy>(cells: &mut Vec<[usize; N]>, labels: &mut Vec<T>, map: &[usize]) {
    let mut count = 0;
    for i in 0..cells.len() {
        let cell = cells[i].map(|v| map[v]);
        if (1..N).all(|j| !cell[..j].contains(&cell[j])) {
            cells[count] = cell;
            labels[count] = labels[i];
            count += 1;
        }
    }
    cells.truncate(count);
    labels.truncate(count);
}

impl Partition {
    /// Improve poor elements without moving nodes across a power plane.
    /// The budget bounds the cumulative travel of any exterior vertex.
    /// A zero budget freezes the complete exterior triangulation.
    pub fn improve(&mut self, tags: &[u32], budget: f64) -> Result<(), MeshingError> {
        if !budget.is_finite()
            || budget < 0.
            || self.surface_parents.iter().any(|&i| i >= tags.len())
        {
            return Err(invalid(
                "expected a nonnegative surface displacement and original boundary tags",
            ));
        }
        let n = self.points.len();
        // Pin seam vertices so neither side can change independently.
        let mut travel: Vec<_> = self
            .points
            .iter()
            .map(|p| {
                if (0..3).any(|k| self.periodic[k] && self.bounds.iter().any(|b| p[k] == b[k])) {
                    f64::INFINITY
                } else {
                    0.
                }
            })
            .collect();
        // Relocation can make a previously inverted contraction feasible.
        for _ in 0..2 {
            self.contract(tags, budget, &mut travel);
            self.smooth(tags, budget, &mut travel);
        }
        let mut map = vec![usize::MAX; n];
        for &i in self.tetrahedra.iter().flatten() {
            map[i] = 0;
        }
        let mut points = Vec::new();
        for (i, id) in map.iter_mut().enumerate() {
            if *id == 0 {
                *id = points.len();
                points.push(self.points[i]);
            }
        }
        self.points = points;
        remap(&mut self.tetrahedra, &mut self.regions, &map);
        remap(&mut self.surface, &mut self.surface_parents, &map);
        self.check()
    }

    fn contract(&mut self, tags: &[u32], budget: f64, travel: &mut [f64]) {
        let n = self.points.len();
        // Rebuild adjacency between disjoint batches. No two accepted
        // changes in a batch can alter the same vertex star.
        for _ in 0..32 {
            let cells = stars(&self.tetrahedra, n);
            let faces = stars(&self.surface, n);
            let mut candidates = Vec::new();
            for t in &self.tetrahedra {
                if quality(t.map(|i| self.points[i])) >= 0.45 {
                    continue;
                }
                for i in 0..4 {
                    for j in 0..i {
                        let (a, b) = (t[i].min(t[j]), t[i].max(t[j]));
                        candidates.push((norm(sub(self.points[a], self.points[b])), a, b));
                    }
                }
            }
            candidates.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap());
            candidates.dedup();
            let mut map: Vec<_> = (0..n).collect();
            let mut busy = vec![false; n];
            let mut changed = false;
            for (length, a, b) in candidates {
                if busy[a] || busy[b] {
                    continue;
                }
                for (u, v) in [(a, b), (b, a)] {
                    if !faces[u].is_empty() && (faces[v].is_empty() || travel[u] + length > budget)
                    {
                        continue;
                    }
                    if !passes(self, &cells[u], &faces[u], u, v)
                        || !link(&self.tetrahedra, &cells, |i| self.regions[i], u, v)
                        || !link(
                            &self.surface,
                            &faces,
                            |i| tags[self.surface_parents[i]],
                            u,
                            v,
                        )
                    {
                        continue;
                    }
                    if !faces[u].is_empty() {
                        travel[v] = travel[v].max(travel[u] + length);
                    }
                    for &t in cells[u].iter().chain(&cells[v]) {
                        for i in self.tetrahedra[t] {
                            busy[i] = true;
                        }
                    }
                    changed = true;
                    map[u] = v;
                    break;
                }
            }
            if !changed {
                break;
            }
            remap(&mut self.tetrahedra, &mut self.regions, &map);
            remap(&mut self.surface, &mut self.surface_parents, &map);
        }
    }
}

// The sine of the smallest angle is the doubled area divided by
// the product of the two longest sides.
fn triangle_score(p: [Point; 3]) -> f64 {
    let mut lengths = [
        norm(sub(p[0], p[1])),
        norm(sub(p[1], p[2])),
        norm(sub(p[2], p[0])),
    ];
    lengths.sort_unstable_by(f64::total_cmp);
    norm(normal(p)) / (lengths[2] * lengths[1])
}

fn project(mut d: Point, basis: &[Point]) -> Point {
    for &axis in basis {
        let c = dot(d, axis);
        d = std::array::from_fn(|i| d[i] - c * axis[i]);
    }
    d
}

impl Partition {
    fn smooth(&mut self, tags: &[u32], budget: f64, travel: &mut [f64]) {
        let cells = stars(&self.tetrahedra, self.points.len());
        let faces = stars(&self.surface, self.points.len());
        for _ in 0..8 {
            for (i, incident) in cells.iter().enumerate() {
                if incident.is_empty() || (!faces[i].is_empty() && travel[i] >= budget) {
                    continue;
                }
                let limit = if faces[i].is_empty() {
                    f64::INFINITY
                } else {
                    budget - travel[i]
                };
                let next = self.relocate(i, incident, &faces[i], tags, limit);
                travel[i] += norm(sub(next, self.points[i]));
                self.points[i] = next;
            }
        }
    }

    fn relocate(
        &self,
        v: usize,
        cells: &[usize],
        faces: &[usize],
        tags: &[u32],
        limit: f64,
    ) -> Point {
        let origin = self.points[v];
        let score = |point: Point| {
            let at = |j| if j == v { point } else { self.points[j] };
            let mut worst = 1_f64;
            for &i in cells {
                let t = self.tetrahedra[i].map(at);
                if determinant(t) <= 0. {
                    return 0.;
                }
                worst = worst.min(quality(t));
            }
            for &i in faces {
                let f = self.surface[i];
                let p = f.map(at);
                if dot(normal(p), normal(f.map(|j| self.points[j]))) <= 0. {
                    return 0.;
                }
                worst = worst.min(triangle_score(p));
            }
            worst
        };
        let mut best = score(origin);
        if best >= 0.35 {
            return origin;
        }
        // Tangent directions must satisfy every incident bisector and
        // the area-weighted tangent plane of each exterior patch.
        let owner = self.regions[cells[0]] as usize;
        let mut basis = Vec::new();
        let mut constrain = |n: Point| {
            let d = project(n, &basis);
            let len = norm(d);
            if len > 1e-10 * norm(n) {
                basis.push(d.map(|x| x / len));
            }
        };
        for &i in cells {
            constrain(sub(self.sites[self.regions[i] as usize], self.sites[owner]));
        }
        let mut patches = std::collections::BTreeMap::new();
        for &i in faces {
            let sum = patches
                .entry(tags[self.surface_parents[i]])
                .or_insert([0.; 3]);
            let n = normal(self.surface[i].map(|j| self.points[j]));
            *sum = std::array::from_fn(|k| sum[k] + n[k]);
        }
        for &n in patches.values() {
            constrain(n);
        }
        if basis.len() >= 3 {
            return origin;
        }
        let mut next = origin;
        let mut directions = Vec::new();
        let mut radius = 0_f64;
        for &i in cells {
            for &j in &self.tetrahedra[i] {
                radius = radius.max(norm(sub(self.points[j], origin)));
            }
        }
        for axis in 0..3 {
            let mut d = [0.; 3];
            d[axis] = 1.;
            let d = project(d, &basis);
            let len = norm(d);
            if len > 1e-8 {
                directions.push(d.map(|x| x / len));
            }
        }
        for fraction in [0.2, 0.07, 0.02, 0.005] {
            let step = limit.min(fraction * radius);
            for &d in &directions {
                for sign in [-1., 1.] {
                    let p = std::array::from_fn(|k| origin[k] + sign * step * d[k]);
                    let q = score(p);
                    if q <= best {
                        continue;
                    }
                    // Moving along an interface may encounter a third grain.
                    let level = self.power(owner, p);
                    if (0..self.sites.len()).any(|i| self.power(i, p) + self.eps < level) {
                        continue;
                    }
                    next = p;
                    best = q;
                }
            }
        }
        next
    }
}

impl Partition {
    /// Replace two same-grain tetrahedra by three around a new interior
    /// diagonal only when every replacement beats the old local minimum.
    /// No vertex or cavity boundary changes.
    pub fn improve_diagonals(&mut self, target: f64) -> Result<(), MeshingError> {
        use std::collections::{HashMap, HashSet};
        if !(target > 0. && target <= 1.) {
            return Err(invalid("expected a mean ratio in (0, 1]"));
        }
        let mut edges = HashSet::new();
        for t in &self.tetrahedra {
            for (i, &u) in t.iter().enumerate() {
                for &v in &t[..i] {
                    edges.insert((u.min(v), u.max(v)));
                }
            }
        }
        let xyz = |t: [usize; 4]| t.map(|i| self.points[i]);
        for _ in 0..4 {
            let mut open = HashMap::<[usize; 3], (usize, usize)>::new();
            let mut used = vec![false; self.tetrahedra.len()];
            let start = used.len();
            for i in 0..start {
                let t = self.tetrahedra[i];
                for k in 0..4 {
                    let u = t[k];
                    let face = std::array::from_fn(|j| t[(k + j + 1) % 4]);
                    let key = crate::face_key(face);
                    let Some((j, v)) = open.remove(&key) else {
                        open.insert(key, (i, u));
                        continue;
                    };
                    if used[j]
                        || self.regions[i] != self.regions[j]
                        || edges.contains(&(u.min(v), u.max(v)))
                    {
                        continue;
                    }
                    let worst = quality(xyz(t)).min(quality(xyz(self.tetrahedra[j])));
                    if worst >= target {
                        continue;
                    }
                    let [a, b, c] = face;
                    let mut next = [[u, v, a, b], [u, v, b, c], [u, v, c, a]];
                    // A convex cavity has consistent winding around the new edge.
                    if determinant(xyz(next[0])) < 0. {
                        for cell in &mut next {
                            cell.swap(0, 1);
                        }
                    }
                    if next
                        .iter()
                        .any(|&cell| determinant(xyz(cell)) <= 0. || quality(xyz(cell)) <= worst)
                    {
                        continue;
                    }
                    // A better local minimum alone can still increase the
                    // number of elements below the requested threshold.
                    let poor = |cell: &&[usize; 4]| quality(xyz(**cell)) < target;
                    if next.iter().filter(poor).count()
                        >= [t, self.tetrahedra[j]].iter().filter(poor).count()
                    {
                        continue;
                    }
                    self.tetrahedra[i] = next[0];
                    self.tetrahedra[j] = next[1];
                    self.tetrahedra.push(next[2]);
                    self.regions.push(self.regions[i]);
                    edges.insert((u.min(v), u.max(v)));
                    used[i] = true;
                    used[j] = true;
                    break;
                }
            }
            if self.tetrahedra.len() == start {
                break;
            }
        }
        self.check()
    }
}
