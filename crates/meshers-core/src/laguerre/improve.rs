//! Constrained contractions, flips, smoothing, and targeted interior refinement
//! restricted to the same material and boundary strata.
use super::{Partition, invalid};
use crate::{MeshingError, Point, cross, determinant, dot, lerp, norm, quality, sub};
use std::collections::{BTreeMap, HashMap, HashSet};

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

fn curved_single_tag(mesh: &Partition, faces: &[usize], tags: &[u32]) -> bool {
    let Some(&first) = faces.first() else {
        return false;
    };
    let tag0 = tags[mesh.surface_parents[first]];
    let n0 = normal(mesh.surface[first].map(|j| mesh.points[j]));
    let l0 = norm(n0);
    if l0 <= 0. {
        return false;
    }
    let mut curved = false;
    for &i in &faces[1..] {
        if tags[mesh.surface_parents[i]] != tag0 {
            return false;
        }
        let n = normal(mesh.surface[i].map(|j| mesh.points[j]));
        let l = norm(n);
        if l <= 0. {
            return false;
        }
        if dot(n0, n) < (1. - 1e-8) * l0 * l {
            curved = true;
        }
    }
    curved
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
    fn initial_travel(&self) -> Vec<f64> {
        // Pin seam vertices so neither side can change independently.
        self.points
            .iter()
            .map(|p| {
                if (0..3).any(|k| self.periodic[k] && self.bounds.iter().any(|b| p[k] == b[k])) {
                    f64::INFINITY
                } else {
                    0.
                }
            })
            .collect()
    }

    fn compact(&mut self) {
        let n = self.points.len();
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
    }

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
        let mut travel = self.initial_travel();
        // Interleave contractions, topology flips, and constrained smoothing.
        for _ in 0..4 {
            let mut changed = self.contract(tags, budget, &mut travel);
            changed |= self.remove_edges(0.25) > 0;
            changed |= self.face_swaps(0.25) > 0;
            changed |= self.smooth(tags, budget, &mut travel, 0.2);
            if !changed {
                break;
            }
        }
        self.compact();
        self.check()
    }

    /// Improve poor elements toward `target` under `budget`, allowing targeted
    /// interior/interface edge bisection when contractions, flips, and smoothing
    /// leave elements below `target`. Exterior surfaces stay within `budget`,
    /// planar boundaries and periodic seams remain fixed, and power bisectors
    /// stay exact.
    pub fn improve_targeted(
        &mut self,
        tags: &[u32],
        budget: f64,
        target: f64,
    ) -> Result<(), MeshingError> {
        if !budget.is_finite()
            || budget < 0.
            || self.surface_parents.iter().any(|&i| i >= tags.len())
        {
            return Err(invalid(
                "expected a nonnegative surface displacement and original boundary tags",
            ));
        }
        if !(target > 0. && target <= 1.) {
            return Err(invalid("expected a mean ratio in (0, 1]"));
        }
        let mut travel = self.initial_travel();
        let sweep_target = target.max(0.25);
        for _ in 0..4 {
            let mut changed = self.contract(tags, budget, &mut travel);
            changed |= self.remove_edges(sweep_target) > 0;
            changed |= self.face_swaps(sweep_target) > 0;
            changed |= self.smooth(tags, budget, &mut travel, target);
            if !changed || self.min_quality() >= target {
                break;
            }
        }
        let max_new_points = (self.points.len() / 20).clamp(64, 2000);
        let initial_points = self.points.len();
        for _ in 0..4 {
            if self.min_quality() >= target
                || self.points.len().saturating_sub(initial_points) >= max_new_points
            {
                break;
            }
            let before_poor = self.count_below(target);
            let before_min = self.min_quality();
            let remaining = max_new_points.saturating_sub(self.points.len() - initial_points);
            let previous = self.clone();
            if self.split_poor_edges(target, tags, &mut travel, remaining) == 0 {
                break;
            }
            self.remove_edges(sweep_target);
            self.face_swaps(sweep_target);
            self.smooth(tags, budget, &mut travel, target);
            self.contract(tags, budget, &mut travel);
            self.remove_edges(sweep_target);
            self.smooth(tags, budget, &mut travel, target);
            let poor = self.count_below(target);
            let min = self.min_quality();
            if poor > before_poor
                || min < before_min
                || (poor == before_poor && min <= before_min + 1e-6)
            {
                *self = previous;
                break;
            }
        }
        self.compact();
        self.check()
    }

    fn count_below(&self, target: f64) -> usize {
        self.tetrahedra
            .iter()
            .filter(|t| quality(t.map(|i| self.points[i])) < target)
            .count()
    }

    fn min_quality(&self) -> f64 {
        self.tetrahedra
            .iter()
            .map(|t| quality(t.map(|i| self.points[i])))
            .fold(f64::INFINITY, f64::min)
    }

    fn contract(&mut self, tags: &[u32], budget: f64, travel: &mut [f64]) -> bool {
        let n = self.points.len();
        let mut any_changed = false;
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
                    let surface_to_interior = !faces[u].is_empty() && faces[v].is_empty();
                    if !faces[u].is_empty() && travel[u] + length > budget {
                        continue;
                    }
                    if surface_to_interior && !curved_single_tag(self, &faces[u], tags) {
                        continue;
                    }
                    if !passes(self, &cells[u], &faces[u], u, v)
                        || !link(&self.tetrahedra, &cells, |i| self.regions[i], u, v)
                        || (!surface_to_interior
                            && !link(
                                &self.surface,
                                &faces,
                                |i| tags[self.surface_parents[i]],
                                u,
                                v,
                            ))
                    {
                        continue;
                    }
                    if surface_to_interior {
                        travel[v] = travel[u] + length;
                    } else if !faces[u].is_empty() {
                        travel[v] = travel[v].max(travel[u] + length);
                    }
                    for &t in cells[u].iter().chain(&cells[v]) {
                        for i in self.tetrahedra[t] {
                            busy[i] = true;
                        }
                    }
                    changed = true;
                    any_changed = true;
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
        any_changed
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

fn push_unit(list: &mut Vec<Point>, v: Point) {
    let len = norm(v);
    if len > 1e-12 {
        list.push(v.map(|x| x / len));
    }
}

impl Partition {
    fn smooth(&mut self, tags: &[u32], budget: f64, travel: &mut [f64], target: f64) -> bool {
        let n = self.points.len();
        let cells = stars(&self.tetrahedra, n);
        let faces = stars(&self.surface, n);
        let mut active = vec![false; n];
        for t in &self.tetrahedra {
            if quality(t.map(|i| self.points[i])) < 0.35 {
                for &v in t {
                    active[v] = true;
                }
            }
        }
        let mut any_moved = false;
        for _ in 0..8 {
            let mut next_active = vec![false; n];
            let mut moved = false;
            for (i, incident) in cells.iter().enumerate() {
                if !active[i]
                    || incident.is_empty()
                    || (!faces[i].is_empty() && travel[i] >= budget)
                {
                    continue;
                }
                let limit = if faces[i].is_empty() {
                    f64::INFINITY
                } else {
                    budget - travel[i]
                };
                let next = self.relocate(i, incident, &faces[i], tags, limit, target);
                let dist = norm(sub(next, self.points[i]));
                if dist > 0. {
                    if !faces[i].is_empty() {
                        travel[i] += dist;
                    }
                    self.points[i] = next;
                    moved = true;
                    any_moved = true;
                    for &c in incident {
                        for &v in &self.tetrahedra[c] {
                            next_active[v] = true;
                        }
                    }
                }
            }
            if !moved {
                break;
            }
            active = next_active;
        }
        any_moved
    }

    fn relocate(
        &self,
        v: usize,
        cells: &[usize],
        faces: &[usize],
        tags: &[u32],
        limit: f64,
        target: f64,
    ) -> Point {
        let origin = self.points[v];
        let old_tri_min = faces
            .iter()
            .map(|&i| triangle_score(self.surface[i].map(|j| self.points[j])))
            .fold(1_f64, f64::min);
        let tri_floor = old_tri_min.min(0.1);
        let score = |point: Point| -> (f64, usize) {
            let at = |j| if j == v { point } else { self.points[j] };
            let mut worst = 1_f64;
            let mut worst_cell = cells[0];
            for &i in cells {
                let t = self.tetrahedra[i].map(at);
                if determinant(t) <= 0. {
                    return (0., worst_cell);
                }
                let q = quality(t);
                if q < worst {
                    worst = q;
                    worst_cell = i;
                }
            }
            for &i in faces {
                let f = self.surface[i];
                let p = f.map(at);
                if dot(normal(p), normal(f.map(|j| self.points[j]))) <= 0.
                    || triangle_score(p) < tri_floor
                {
                    return (0., worst_cell);
                }
            }
            (worst, worst_cell)
        };
        let (mut best, mut worst_cell) = score(origin);
        if best >= 0.35 {
            return origin;
        }
        // Build power-bisector constraints (always strictly enforced).
        let owner = self.regions[cells[0]] as usize;
        let mut power_basis = Vec::new();
        let add_constraint = |basis: &mut Vec<Point>, n: Point| {
            let d = project(n, basis);
            let len = norm(d);
            if len > 1e-10 * norm(n) {
                basis.push(d.map(|x| x / len));
            }
        };
        for &i in cells {
            add_constraint(
                &mut power_basis,
                sub(self.sites[self.regions[i] as usize], self.sites[owner]),
            );
        }
        if power_basis.len() >= 3 {
            return origin;
        }
        let mut tangent_basis = power_basis.clone();
        let mut patches = BTreeMap::new();
        for &i in faces {
            let sum = patches
                .entry(tags[self.surface_parents[i]])
                .or_insert([0.; 3]);
            let n = normal(self.surface[i].map(|j| self.points[j]));
            *sum = std::array::from_fn(|k| sum[k] + n[k]);
        }
        for &n in patches.values() {
            add_constraint(&mut tangent_basis, n);
        }

        let mut radius = 0_f64;
        let mut neighbor_sum = [0.; 3];
        let mut neighbor_count = 0usize;
        for &i in cells {
            for &j in &self.tetrahedra[i] {
                if j != v {
                    radius = radius.max(norm(sub(self.points[j], origin)));
                    for (sum, &coord) in neighbor_sum.iter_mut().zip(&self.points[j]) {
                        *sum += coord;
                    }
                    neighbor_count += 1;
                }
            }
        }
        let centroid = neighbor_sum.map(|x| x / neighbor_count.max(1) as f64);
        let mut current = origin;

        let search = |basis: &[Point],
                      current: &mut Point,
                      best: &mut f64,
                      worst_cell: &mut usize| {
            if basis.len() >= 3 {
                return;
            }
            let mut free = Vec::new();
            for axis in 0..3 {
                let mut d = [0.; 3];
                d[axis] = 1.;
                let d = project(project(d, basis), &free);
                let len = norm(d);
                if len > 1e-8 {
                    free.push(d.map(|x| x / len));
                }
            }
            if free.is_empty() {
                return;
            }
            for _ in 0..3 {
                let mut directions = free.clone();
                if free.len() >= 2 {
                    push_unit(
                        &mut directions,
                        std::array::from_fn(|k| free[0][k] + free[1][k]),
                    );
                    push_unit(
                        &mut directions,
                        std::array::from_fn(|k| free[0][k] - free[1][k]),
                    );
                }
                push_unit(&mut directions, project(sub(centroid, *current), basis));
                let wt = self.tetrahedra[*worst_cell];
                let opp: Vec<_> = wt.into_iter().filter(|&j| j != v).collect();
                if opp.len() == 3 {
                    let n = normal([
                        self.points[opp[0]],
                        self.points[opp[1]],
                        self.points[opp[2]],
                    ]);
                    let sign = if dot(n, sub(*current, self.points[opp[0]])) >= 0. {
                        1.
                    } else {
                        -1.
                    };
                    push_unit(&mut directions, project(n.map(|x| sign * x), basis));
                }
                let mut improved = false;
                for fraction in [0.35, 0.15, 0.06, 0.02, 0.006, 0.002] {
                    let step = fraction * radius;
                    for &d in &directions {
                        for sign in [1., -1.] {
                            let mut p = std::array::from_fn(|k| current[k] + sign * step * d[k]);
                            let disp = norm(sub(p, origin));
                            if disp > limit {
                                if limit <= 0. {
                                    continue;
                                }
                                let scale = limit / disp;
                                p = std::array::from_fn(|k| origin[k] + (p[k] - origin[k]) * scale);
                            }
                            let (q, wc) = score(p);
                            if q <= *best + 1e-12 {
                                continue;
                            }
                            // Moving along an interface may encounter a third grain.
                            let level = self.power(owner, p);
                            if (0..self.sites.len()).any(|i| self.power(i, p) + self.eps < level) {
                                continue;
                            }
                            *current = p;
                            *best = q;
                            *worst_cell = wc;
                            improved = true;
                        }
                    }
                }
                if !improved {
                    break;
                }
            }
        };

        // First try tangential motion (preserves exterior surface planes and curves).
        search(&tangent_basis, &mut current, &mut best, &mut worst_cell);
        // If a poor element still falls below target on a curved single-tag wall,
        // allow constrained displacement within the remaining travel budget while
        // keeping every incident power bisector exact. Planar faces stay locked.
        if best < target && limit > 0. && !faces.is_empty() && curved_single_tag(self, faces, tags)
        {
            search(&power_basis, &mut current, &mut best, &mut worst_cell);
        }
        current
    }
}

/// Optimal max-min triangulation of a polygon `ring` around removed edge `(u, v)`.
/// Returns `(min_quality, triangles)` where each triangle is `[i, j, m]` indexing `ring`.
#[allow(clippy::too_many_arguments)]
fn triangulate_ring(
    points: &[Point],
    ring: &[usize],
    u: usize,
    v: usize,
    all_edges: &HashSet<(usize, usize)>,
    all_faces: &HashSet<[usize; 3]>,
) -> Option<(f64, Vec<[usize; 3]>)> {
    let m = ring.len();
    if !(3..=7).contains(&m) {
        return None;
    }
    let xyz = |t: [usize; 4]| t.map(|i| points[i]);
    let mut best = [[0_f64; 8]; 8];
    let mut split = [[usize::MAX; 8]; 8];
    for i in 0..m - 1 {
        best[i][i + 1] = f64::INFINITY;
    }
    for len in 2..m {
        for i in 0..m - len {
            let j = i + len;
            // Internal chords of the polygon must not duplicate existing mesh edges.
            if (i != 0 || j != m - 1)
                && all_edges.contains(&(ring[i].min(ring[j]), ring[i].max(ring[j])))
            {
                continue;
            }
            let mut best_q = 0_f64;
            let mut best_k = usize::MAX;
            for k in i + 1..j {
                let left = best[i][k];
                let right = best[k][j];
                if left <= best_q || right <= best_q {
                    continue;
                }
                let (a, b, c) = (ring[i], ring[k], ring[j]);
                if all_faces.contains(&crate::face_key([a, b, c])) {
                    continue;
                }
                let t_u = [a, c, b, u];
                let t_v = [a, b, c, v];
                if determinant(xyz(t_u)) <= 0. || determinant(xyz(t_v)) <= 0. {
                    continue;
                }
                let q = quality(xyz(t_u))
                    .min(quality(xyz(t_v)))
                    .min(left)
                    .min(right);
                if q > best_q {
                    best_q = q;
                    best_k = k;
                }
            }
            best[i][j] = best_q;
            split[i][j] = best_k;
        }
    }
    if best[0][m - 1] <= 0. {
        return None;
    }
    let mut tris = Vec::with_capacity(m - 2);
    let mut stack = vec![(0, m - 1)];
    while let Some((i, j)) = stack.pop() {
        if j <= i + 1 {
            continue;
        }
        let k = split[i][j];
        if k == usize::MAX {
            return None;
        }
        tris.push([ring[i], ring[k], ring[j]]);
        stack.push((i, k));
        stack.push((k, j));
    }
    Some((best[0][m - 1], tris))
}

impl Partition {
    /// Optimal edge removal around poor interior single-grain edges (`k -> 2k-4`)
    /// and interior 2-grain planar power-bisector edges (`k_a + k_b -> 2k - 4`).
    /// Preserves all vertex coordinates, exterior surface, grain volumes, and power planes.
    fn remove_edges(&mut self, target: f64) -> usize {
        let mut total_swaps = 0;
        let surf_edges: HashSet<(usize, usize)> = self
            .surface
            .iter()
            .flat_map(|f| {
                [
                    (f[0].min(f[1]), f[0].max(f[1])),
                    (f[1].min(f[2]), f[1].max(f[2])),
                    (f[2].min(f[0]), f[2].max(f[0])),
                ]
            })
            .collect();
        for _ in 0..6 {
            let mut hot = HashSet::new();
            for t in &self.tetrahedra {
                if quality(t.map(|i| self.points[i])) >= target {
                    continue;
                }
                for i in 1..4 {
                    for j in 0..i {
                        let e = (t[i].min(t[j]), t[i].max(t[j]));
                        if !surf_edges.contains(&e) {
                            hot.insert(e);
                        }
                    }
                }
            }
            if hot.is_empty() {
                break;
            }
            let mut all_edges = HashSet::with_capacity(self.tetrahedra.len() * 2);
            let mut all_faces = HashSet::with_capacity(self.tetrahedra.len() * 2);
            let mut edge_tets: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
            for (tid, &t) in self.tetrahedra.iter().enumerate() {
                for i in 1..4 {
                    for j in 0..i {
                        let e = (t[i].min(t[j]), t[i].max(t[j]));
                        all_edges.insert(e);
                        if hot.contains(&e) {
                            edge_tets.entry(e).or_default().push(tid);
                        }
                    }
                }
                for k in 0..4 {
                    let f = [t[(k + 1) % 4], t[(k + 2) % 4], t[(k + 3) % 4]];
                    all_faces.insert(crate::face_key(f));
                }
            }
            let xyz = |t: [usize; 4]| t.map(|i| self.points[i]);
            let mut ordered: Vec<_> = edge_tets
                .iter()
                .map(|(&e, tets)| {
                    let worst = tets
                        .iter()
                        .map(|&tid| quality(xyz(self.tetrahedra[tid])))
                        .fold(f64::INFINITY, f64::min);
                    (worst, e)
                })
                .collect();
            ordered.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

            let n_start = self.tetrahedra.len();
            let mut used = vec![false; n_start];
            let mut dead = vec![false; n_start];
            let mut extra_tets = Vec::new();
            let mut extra_regions = Vec::new();
            let mut swaps = 0;

            for (_, (u, v)) in ordered {
                let incident = &edge_tets[&(u, v)];
                let k = incident.len();
                if !(3..=8).contains(&k) || incident.iter().any(|&tid| used[tid]) {
                    continue;
                }
                let worst_before = incident
                    .iter()
                    .map(|&tid| quality(xyz(self.tetrahedra[tid])))
                    .fold(f64::INFINITY, f64::min);
                if worst_before >= target {
                    continue;
                }
                let poor_before = incident
                    .iter()
                    .filter(|&&tid| quality(xyz(self.tetrahedra[tid])) < target)
                    .count();

                // Build directed link cycle around (u, v).
                let mut next_map: HashMap<usize, (usize, u32)> = HashMap::with_capacity(k);
                let mut valid_ring = true;
                for &tid in incident {
                    let t = self.tetrahedra[tid];
                    let mut other = [0usize; 2];
                    let mut idx = 0;
                    for x in t {
                        if x != u && x != v {
                            other[idx] = x;
                            idx += 1;
                        }
                    }
                    let (mut a, mut b) = (other[0], other[1]);
                    if determinant(xyz([u, v, a, b])) < 0. {
                        std::mem::swap(&mut a, &mut b);
                    }
                    if next_map.insert(a, (b, self.regions[tid])).is_some() {
                        valid_ring = false;
                        break;
                    }
                }
                if !valid_ring || next_map.len() != k {
                    continue;
                }
                let start_v = *next_map.keys().min().unwrap();
                let mut ring_v = Vec::with_capacity(k);
                let mut ring_r = Vec::with_capacity(k);
                let mut cur = start_v;
                for _ in 0..k {
                    let Some(&(nxt, reg)) = next_map.get(&cur) else {
                        valid_ring = false;
                        break;
                    };
                    ring_v.push(cur);
                    ring_r.push(reg);
                    cur = nxt;
                }
                if !valid_ring || cur != start_v {
                    continue;
                }

                // Count region transitions around the cycle.
                let mut transitions = Vec::new();
                for i in 0..k {
                    if ring_r[i] != ring_r[(i + k - 1) % k] {
                        transitions.push(i);
                    }
                }

                type SwapReplacement = (
                    f64,
                    Vec<([usize; 4], u32)>,
                    Vec<(usize, usize)>,
                    Vec<[usize; 3]>,
                );
                let mut replacement: Option<SwapReplacement> = None;

                if transitions.is_empty() && k <= 7 {
                    // Single-grain interior edge removal (k -> 2k - 4).
                    let reg = ring_r[0];
                    if let Some((q, tris)) =
                        triangulate_ring(&self.points, &ring_v, u, v, &all_edges, &all_faces)
                        && q > worst_before + 1e-12
                    {
                        let mut cells = Vec::with_capacity(tris.len() * 2);
                        let mut new_edges = Vec::new();
                        let mut new_faces = Vec::new();
                        for [a, b, c] in tris {
                            cells.push(([a, c, b, u], reg));
                            cells.push(([a, b, c, v], reg));
                            new_faces.push(crate::face_key([a, b, c]));
                            for (x, y) in [(a, b), (b, c), (c, a)] {
                                let e = (x.min(y), x.max(y));
                                new_edges.push(e);
                                new_faces.push(crate::face_key([x, y, u]));
                                new_faces.push(crate::face_key([x, y, v]));
                            }
                        }
                        replacement = Some((q, cells, new_edges, new_faces));
                    }
                } else if transitions.len() == 2 {
                    // Two-grain planar power-bisector interface edge removal.
                    let (s1, s2) = (transitions[0], transitions[1]);
                    let r_a = ring_r[s1];
                    let r_b = ring_r[s2];
                    let k_a = (s2 + k - s1) % k;
                    let k_b = k - k_a;
                    if r_a != r_b && (2..=6).contains(&k_a) && (2..=6).contains(&k_b) {
                        let p = ring_v[s1];
                        let q = ring_v[s2];
                        let chord = (p.min(q), p.max(q));
                        let on_bisector = |node: usize| {
                            (self.power(r_a as usize, self.points[node])
                                - self.power(r_b as usize, self.points[node]))
                            .abs()
                                <= 4. * self.eps
                        };
                        if !all_edges.contains(&chord) && on_bisector(p) && on_bisector(q) {
                            let poly_a: Vec<_> = (0..=k_a).map(|d| ring_v[(s1 + d) % k]).collect();
                            let poly_b: Vec<_> = (0..=k_b).map(|d| ring_v[(s2 + d) % k]).collect();
                            if let (Some((qa, tris_a)), Some((qb, tris_b))) = (
                                triangulate_ring(
                                    &self.points,
                                    &poly_a,
                                    u,
                                    v,
                                    &all_edges,
                                    &all_faces,
                                ),
                                triangulate_ring(
                                    &self.points,
                                    &poly_b,
                                    u,
                                    v,
                                    &all_edges,
                                    &all_faces,
                                ),
                            ) {
                                let q_min = qa.min(qb);
                                if q_min > worst_before + 1e-12 {
                                    let mut cells =
                                        Vec::with_capacity((tris_a.len() + tris_b.len()) * 2);
                                    let mut new_edges = vec![chord];
                                    let mut new_faces = vec![
                                        crate::face_key([p, q, u]),
                                        crate::face_key([p, q, v]),
                                    ];
                                    for (tris, reg) in [(tris_a, r_a), (tris_b, r_b)] {
                                        for [a, b, c] in tris {
                                            cells.push(([a, c, b, u], reg));
                                            cells.push(([a, b, c, v], reg));
                                            new_faces.push(crate::face_key([a, b, c]));
                                            for (x, y) in [(a, b), (b, c), (c, a)] {
                                                let e = (x.min(y), x.max(y));
                                                new_edges.push(e);
                                                new_faces.push(crate::face_key([x, y, u]));
                                                new_faces.push(crate::face_key([x, y, v]));
                                            }
                                        }
                                    }
                                    replacement = Some((q_min, cells, new_edges, new_faces));
                                }
                            }
                        }
                    }
                }

                let Some((_, cells, new_edges, new_faces)) = replacement else {
                    continue;
                };
                let poor_after = cells
                    .iter()
                    .filter(|(c, _)| quality(xyz(*c)) < target)
                    .count();
                // Do not increase the number of cells below target.
                if poor_after > poor_before {
                    continue;
                }
                for (slot, &(cell, reg)) in cells.iter().enumerate() {
                    if slot < k {
                        let tid = incident[slot];
                        self.tetrahedra[tid] = cell;
                        self.regions[tid] = reg;
                    } else {
                        extra_tets.push(cell);
                        extra_regions.push(reg);
                    }
                }
                for &tid in &incident[cells.len().min(k)..] {
                    dead[tid] = true;
                }
                for &tid in incident {
                    used[tid] = true;
                }
                all_edges.remove(&(u, v));
                all_edges.extend(new_edges);
                all_faces.extend(new_faces);
                swaps += 1;
            }

            if swaps == 0 {
                break;
            }
            if dead.iter().any(|&d| d) {
                let mut write = 0;
                for (read, &is_dead) in dead.iter().enumerate().take(n_start) {
                    if !is_dead {
                        self.tetrahedra[write] = self.tetrahedra[read];
                        self.regions[write] = self.regions[read];
                        write += 1;
                    }
                }
                self.tetrahedra.truncate(write);
                self.regions.truncate(write);
            }
            self.tetrahedra.extend(extra_tets);
            self.regions.extend(extra_regions);
            total_swaps += swaps;
        }
        total_swaps
    }

    fn face_swaps(&mut self, target: f64) -> usize {
        let mut total = 0;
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
                    total += 1;
                    break;
                }
            }
            if self.tetrahedra.len() == start {
                break;
            }
        }
        total
    }

    /// Bisect non-surface edges of remaining poor tetrahedra and immediately
    /// smooth the newly inserted interior or power-bisector vertices.
    fn split_poor_edges(
        &mut self,
        target: f64,
        tags: &[u32],
        travel: &mut Vec<f64>,
        max_splits: usize,
    ) -> usize {
        if max_splits == 0 {
            return 0;
        }
        let surf_edges: HashSet<(usize, usize)> = self
            .surface
            .iter()
            .flat_map(|f| {
                [
                    (f[0].min(f[1]), f[0].max(f[1])),
                    (f[1].min(f[2]), f[1].max(f[2])),
                    (f[2].min(f[0]), f[2].max(f[0])),
                ]
            })
            .collect();
        let mut poor_tets: Vec<(f64, usize)> = self
            .tetrahedra
            .iter()
            .enumerate()
            .filter_map(|(tid, t)| {
                let q = quality(t.map(|i| self.points[i]));
                (q < target).then_some((q, tid))
            })
            .collect();
        if poor_tets.is_empty() {
            return 0;
        }
        poor_tets.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

        let mut candidate_edges = HashSet::new();
        for &(_, tid) in &poor_tets {
            let t = self.tetrahedra[tid];
            for i in 1..4 {
                for j in 0..i {
                    let e = (t[i].min(t[j]), t[i].max(t[j]));
                    if !surf_edges.contains(&e) {
                        candidate_edges.insert(e);
                    }
                }
            }
        }
        if candidate_edges.is_empty() {
            return 0;
        }
        let mut edge_tets: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (tid, &t) in self.tetrahedra.iter().enumerate() {
            for i in 1..4 {
                for j in 0..i {
                    let e = (t[i].min(t[j]), t[i].max(t[j]));
                    if candidate_edges.contains(&e) {
                        edge_tets.entry(e).or_default().push(tid);
                    }
                }
            }
        }
        let mut used_tet = vec![false; self.tetrahedra.len()];
        let mut new_vertices = Vec::new();
        let mut splits = 0;

        for (_, tid) in poor_tets {
            if splits >= max_splits {
                break;
            }
            if used_tet[tid] {
                continue;
            }
            let t = self.tetrahedra[tid];
            // Pick the best splittable non-surface edge: prefer fewer distinct
            // incident regions (so the midpoint has maximum smoothing freedom),
            // breaking ties by longest edge.
            let mut best: Option<(usize, f64, (usize, usize))> = None;
            for i in 1..4 {
                for j in 0..i {
                    let e = (t[i].min(t[j]), t[i].max(t[j]));
                    let Some(inc) = edge_tets.get(&e) else {
                        continue;
                    };
                    if inc.iter().any(|&c| used_tet[c]) {
                        continue;
                    }
                    let mut regs: Vec<u32> = inc.iter().map(|&c| self.regions[c]).collect();
                    regs.sort_unstable();
                    regs.dedup();
                    let n_regs = regs.len();
                    if n_regs > 2 {
                        continue;
                    }
                    let len = norm(sub(self.points[e.0], self.points[e.1]));
                    if best.is_none_or(|(br, bl, _)| n_regs < br || (n_regs == br && len > bl)) {
                        best = Some((n_regs, len, e));
                    }
                }
            }
            let Some((_, _, (a, b))) = best else {
                continue;
            };
            let mid = lerp(self.points[a], self.points[b], 0.5);
            if mid == self.points[a] || mid == self.points[b] {
                continue;
            }
            let m = self.points.len();
            self.points.push(mid);
            travel.push(0.);
            let inc = &edge_tets[&(a, b)];
            for &c in inc {
                used_tet[c] = true;
                let old = self.tetrahedra[c];
                let reg = self.regions[c];
                let t1 = old.map(|x| if x == b { m } else { x });
                let t2 = old.map(|x| if x == a { m } else { x });
                self.tetrahedra[c] = t1;
                self.tetrahedra.push(t2);
                self.regions.push(reg);
            }
            new_vertices.push(m);
            splits += 1;
        }
        if splits > 0 {
            let cells = stars(&self.tetrahedra, self.points.len());
            let faces = stars(&self.surface, self.points.len());
            for m in new_vertices {
                let next = self.relocate(m, &cells[m], &faces[m], tags, f64::INFINITY, target);
                self.points[m] = next;
            }
        }
        splits
    }

    /// Improve connectivity below `target` without moving, adding, or removing
    /// vertices or altering the exterior surface. Uses interior edge removals,
    /// planar 2-grain interface edge swaps, and 2-3 face swaps.
    pub fn improve_diagonals(&mut self, target: f64) -> Result<(), MeshingError> {
        if !(target > 0. && target <= 1.) {
            return Err(invalid("expected a mean ratio in (0, 1]"));
        }
        for _ in 0..4 {
            let a = self.remove_edges(target);
            let b = self.face_swaps(target);
            if a == 0 && b == 0 {
                break;
            }
        }
        self.check()
    }
}
