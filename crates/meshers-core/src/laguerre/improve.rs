//! Constrained contractions, flips, smoothing, and targeted interior refinement
//! restricted to the same material and boundary strata.
use super::{Partition, invalid};
use crate::{MeshingError, Point, cross, determinant, dot, lerp, norm, sub};
use std::collections::HashSet;

type FastHashSet<K> = HashSet<K, foldhash::fast::RandomState>;

const CONTRACT_Q3_LIMIT: f64 = 0.45 * 0.45 * 0.45;
const SMOOTH_Q3_LIMIT: f64 = 0.35 * 0.35 * 0.35;

/// Compute signed 6x volume (`determinant`) and sum of six squared edge lengths in one pass.
#[inline]
fn det_and_edge_sum(p: [Point; 4]) -> (f64, f64) {
    let e01 = sub(p[1], p[0]);
    let e02 = sub(p[2], p[0]);
    let e03 = sub(p[3], p[0]);
    let det = dot(e01, cross(e02, e03));
    let e12 = sub(p[2], p[1]);
    let e13 = sub(p[3], p[1]);
    let e23 = sub(p[3], p[2]);
    let s = dot(e01, e01)
        + dot(e02, e02)
        + dot(e03, e03)
        + dot(e12, e12)
        + dot(e13, e13)
        + dot(e23, e23);
    (det, s)
}

/// Mean-ratio quality from precomputed `det` and `squared_edge_sum`, avoiding `powf(2/3)`.
#[inline]
fn quality_from_det_s(det: f64, s: f64) -> f64 {
    if det == 0.0 && s > 0.0 {
        return 0.0;
    }
    let c = (det.abs() * 0.5).cbrt();
    12.0 * (c * c) / s
}

/// Cubed mean-ratio quality `q^3 = 432 * det^2 / s^3`, strictly monotonic in `q >= 0`
/// with safe fallback for extreme scales or degenerate cells.
#[inline]
fn quality_cubed_from_det_s(det: f64, s: f64) -> f64 {
    if det == 0.0 && s > 0.0 {
        return 0.0;
    }
    let d2 = det * det;
    let s3 = s * s * s;
    if d2.is_normal() && s3.is_normal() {
        let q3 = 432.0 * d2 / s3;
        if q3.is_finite() {
            return q3;
        }
    }
    let q = quality_from_det_s(det, s);
    q * q * q
}

#[inline]
fn tet_quality_cubed(points: &[Point], t: [usize; 4]) -> f64 {
    let (det, s) = det_and_edge_sum(t.map(|i| points[i]));
    quality_cubed_from_det_s(det, s)
}

/// Contiguous vertex-to-cell CSR adjacency table.
#[derive(Default)]
struct Stars {
    offsets: Vec<usize>,
    cursors: Vec<usize>,
    data: Vec<usize>,
    valid: bool,
}

impl Stars {
    fn ensure<const N: usize>(&mut self, cells: &[[usize; N]], count: usize) {
        if self.valid && self.offsets.len() == count + 1 {
            return;
        }
        self.offsets.clear();
        self.offsets.resize(count + 1, 0);
        for cell in cells {
            for &v in cell {
                self.offsets[v + 1] += 1;
            }
        }
        for i in 1..=count {
            self.offsets[i] += self.offsets[i - 1];
        }
        let total = self.offsets[count];
        self.data.resize(total, 0);
        self.cursors.clear();
        self.cursors.extend_from_slice(&self.offsets[..count]);
        for (tid, cell) in cells.iter().enumerate() {
            for &v in cell {
                let pos = self.cursors[v];
                self.data[pos] = tid;
                self.cursors[v] = pos + 1;
            }
        }
        self.valid = true;
    }

    fn extend_empty(&mut self, new_count: usize) {
        if self.valid && self.offsets.len() <= new_count + 1 {
            let end = *self.offsets.last().unwrap_or(&0);
            self.offsets.resize(new_count + 1, end);
        }
    }

    #[inline]
    fn get(&self, v: usize) -> &[usize] {
        &self.data[self.offsets[v]..self.offsets[v + 1]]
    }

    #[inline]
    fn has_edge<const N: usize>(&self, cells: &[[usize; N]], u: usize, v: usize) -> bool {
        let su = self.get(u);
        let sv = self.get(v);
        let (star, other) = if su.len() <= sv.len() {
            (su, v)
        } else {
            (sv, u)
        };
        star.iter().any(|&tid| cells[tid].contains(&other))
    }

    #[inline]
    fn has_face(&self, cells: &[[usize; 4]], a: usize, b: usize, c: usize) -> bool {
        let sa = self.get(a);
        let sb = self.get(b);
        let sc = self.get(c);
        let (star, x, y) = if sa.len() <= sb.len() && sa.len() <= sc.len() {
            (sa, b, c)
        } else if sb.len() <= sc.len() {
            (sb, a, c)
        } else {
            (sc, a, b)
        };
        star.iter().any(|&tid| {
            let t = cells[tid];
            t.contains(&x) && t.contains(&y)
        })
    }

    #[inline]
    fn collect_edge_cells<const N: usize>(
        &self,
        cells: &[[usize; N]],
        u: usize,
        v: usize,
        out: &mut Vec<usize>,
    ) {
        out.clear();
        let su = self.get(u);
        let sv = self.get(v);
        let (star, other) = if su.len() <= sv.len() {
            (su, v)
        } else {
            (sv, u)
        };
        for &tid in star {
            if cells[tid].contains(&other) {
                out.push(tid);
            }
        }
    }

    #[inline]
    fn other_tet_across_face(
        &self,
        cells: &[[usize; 4]],
        tid: usize,
        face: [usize; 3],
    ) -> Option<usize> {
        let [a, b, c] = face;
        let sa = self.get(a);
        let sb = self.get(b);
        let sc = self.get(c);
        let (star, x, y) = if sa.len() <= sb.len() && sa.len() <= sc.len() {
            (sa, b, c)
        } else if sb.len() <= sc.len() {
            (sb, a, c)
        } else {
            (sc, a, b)
        };
        for &other in star {
            if other != tid {
                let t = cells[other];
                if t.contains(&x) && t.contains(&y) {
                    return Some(other);
                }
            }
        }
        None
    }
}

/// Cached per-tet qualities, vertex-to-cell/face CSRs, surface-edge set, and
/// vertex-level dirty tracking shared across improvement stages.
struct ImproveState {
    tet_q3: Vec<f64>,
    q3_valid: bool,
    v2c: Stars,
    v2f: Stars,
    surf_edges: FastHashSet<(usize, usize)>,
    surf_edges_valid: bool,
    rem_full_scan: bool,
    rem_last_target: f64,
    rem_dirty_v: Vec<bool>,
    fs_full_scan: bool,
    fs_last_target: f64,
    fs_dirty_v: Vec<bool>,
}

impl Default for ImproveState {
    fn default() -> Self {
        Self {
            tet_q3: Vec::new(),
            q3_valid: false,
            v2c: Stars::default(),
            v2f: Stars::default(),
            surf_edges: FastHashSet::default(),
            surf_edges_valid: false,
            rem_full_scan: true,
            rem_last_target: -1.0,
            rem_dirty_v: Vec::new(),
            fs_full_scan: true,
            fs_last_target: -1.0,
            fs_dirty_v: Vec::new(),
        }
    }
}

impl ImproveState {
    fn mark_all_dirty(&mut self) {
        self.rem_full_scan = true;
        self.fs_full_scan = true;
    }

    fn ensure_dirty_len(&mut self, n: usize) {
        if self.rem_dirty_v.len() < n {
            self.rem_dirty_v.resize(n, false);
        }
        if self.fs_dirty_v.len() < n {
            self.fs_dirty_v.resize(n, false);
        }
    }

    fn ensure_q3(&mut self, mesh: &Partition) {
        if self.q3_valid && self.tet_q3.len() == mesh.tetrahedra.len() {
            return;
        }
        self.tet_q3.clear();
        self.tet_q3.reserve(mesh.tetrahedra.len());
        for &t in &mesh.tetrahedra {
            self.tet_q3.push(tet_quality_cubed(&mesh.points, t));
        }
        self.q3_valid = true;
    }

    fn ensure_surf_edges(&mut self, mesh: &Partition) {
        if self.surf_edges_valid {
            return;
        }
        self.surf_edges.clear();
        self.surf_edges.reserve(mesh.surface.len() * 2);
        for f in &mesh.surface {
            self.surf_edges.insert((f[0].min(f[1]), f[0].max(f[1])));
            self.surf_edges.insert((f[1].min(f[2]), f[1].max(f[2])));
            self.surf_edges.insert((f[2].min(f[0]), f[2].max(f[0])));
        }
        self.surf_edges_valid = true;
    }

    /// Combined `(min_quality, count_below_target)` reduction over cached cubed qualities.
    fn quality_stats(&mut self, mesh: &Partition, target: f64) -> (f64, usize) {
        self.ensure_q3(mesh);
        let target_q3 = target * target * target;
        let mut min_q3 = f64::INFINITY;
        let mut worst_tid = usize::MAX;
        let mut poor = 0usize;
        for (tid, &q3) in self.tet_q3.iter().enumerate() {
            if q3 < min_q3 {
                min_q3 = q3;
                worst_tid = tid;
            }
            if q3 < target_q3 {
                poor += 1;
            }
        }
        let min_q = if worst_tid == usize::MAX {
            f64::INFINITY
        } else if min_q3.is_normal() || min_q3 == 0.0 {
            min_q3.cbrt()
        } else {
            let (det, s) = det_and_edge_sum(mesh.tetrahedra[worst_tid].map(|i| mesh.points[i]));
            quality_from_det_s(det, s)
        };
        (min_q, poor)
    }
}

// The common part of any two simplices in the vertex links must belong
// to the edge link. Check both the full complex and each labelled patch.
fn link<const N: usize>(
    cells: &[[usize; N]],
    incident: &Stars,
    label: impl Fn(usize) -> u32,
    u: usize,
    v: usize,
    edge_buf: &mut Vec<([usize; N], u32)>,
    v_buf: &mut Vec<([usize; N], u32)>,
) -> bool {
    let inc_u = incident.get(u);
    let inc_v = incident.get(v);
    edge_buf.clear();
    for &i in inc_u {
        let ci = cells[i];
        if ci.contains(&v) {
            edge_buf.push((ci, label(i)));
        }
    }
    if edge_buf.is_empty() && !inc_u.is_empty() {
        return false;
    }
    for &a in inc_u {
        let la = label(a);
        if !edge_buf.iter().any(|&(_, li)| li == la) {
            return false;
        }
    }
    // Preload `inc_v` simplices not containing `u` into a contiguous L1 buffer
    // so the inner loop never reloads `cells[b]` or `label(b)` from RAM.
    v_buf.clear();
    for &b in inc_v {
        let cb = cells[b];
        if !cb.contains(&u) {
            v_buf.push((cb, label(b)));
        }
    }
    if v_buf.is_empty() {
        return true;
    }
    for &a in inc_u {
        let ca = cells[a];
        if ca.contains(&v) {
            continue;
        }
        let la = label(a);
        for &(cb, lb) in v_buf.iter() {
            let mut shared = [0usize; N];
            let mut n_shared = 0usize;
            for &x in &ca {
                if cb.contains(&x) {
                    shared[n_shared] = x;
                    n_shared += 1;
                }
            }
            // If `ca` and `cb` share no vertices, any edge simplex with label `la`
            // (already guaranteed to exist above) satisfies the link condition.
            if n_shared == 0 {
                continue;
            }
            let ok = if la == lb {
                edge_buf
                    .iter()
                    .any(|&(ci, li)| li == la && shared[..n_shared].iter().all(|x| ci.contains(x)))
            } else {
                edge_buf
                    .iter()
                    .any(|&(ci, _)| shared[..n_shared].iter().all(|x| ci.contains(x)))
            };
            if !ok {
                return false;
            }
        }
    }
    true
}

#[inline]
fn normal([a, b, c]: [Point; 3]) -> Point {
    cross(sub(b, a), sub(c, a))
}

fn passes(
    mesh: &Partition,
    cells: &[usize],
    faces: &[usize],
    u: usize,
    v: usize,
    tet_q3: &[f64],
) -> bool {
    let replace = |i| mesh.points[if i == u { v } else { i }];
    let mut before_q3 = f64::INFINITY;
    for &i in cells {
        before_q3 = before_q3.min(tet_q3[i]);
    }
    let mut after_q3 = f64::INFINITY;
    for &i in cells {
        let t = mesh.tetrahedra[i];
        if !t.contains(&v) {
            let p = t.map(replace);
            let (det, s) = det_and_edge_sum(p);
            if det <= 0. {
                return false;
            }
            let q3 = quality_cubed_from_det_s(det, s);
            if q3 <= before_q3 {
                return false;
            }
            after_q3 = after_q3.min(q3);
        }
    }
    if after_q3 <= before_q3 || !after_q3.is_finite() {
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

fn remap_tets_with_q3(
    points: &[Point],
    cells: &mut Vec<[usize; 4]>,
    regions: &mut Vec<u32>,
    tet_q3: &mut Vec<f64>,
    map: &[usize],
) {
    let mut count = 0;
    for i in 0..cells.len() {
        let old = cells[i];
        let cell = old.map(|v| map[v]);
        if (1..4).all(|j| !cell[..j].contains(&cell[j])) {
            cells[count] = cell;
            regions[count] = regions[i];
            tet_q3[count] = if cell == old {
                tet_q3[i]
            } else {
                tet_quality_cubed(points, cell)
            };
            count += 1;
        }
    }
    cells.truncate(count);
    regions.truncate(count);
    tet_q3.truncate(count);
}

fn remap_surface(faces: &mut Vec<[usize; 3]>, parents: &mut Vec<usize>, map: &[usize]) -> bool {
    let mut count = 0;
    let mut changed = false;
    for i in 0..faces.len() {
        let old = faces[i];
        let face = old.map(|v| map[v]);
        if (1..3).all(|j| !face[..j].contains(&face[j])) {
            if face != old {
                changed = true;
            }
            faces[count] = face;
            parents[count] = parents[i];
            count += 1;
        } else {
            changed = true;
        }
    }
    faces.truncate(count);
    parents.truncate(count);
    changed
}

#[inline]
fn opposite_vertex(t: [usize; 4], face: [usize; 3]) -> usize {
    for &x in &t {
        if x != face[0] && x != face[1] && x != face[2] {
            return x;
        }
    }
    t[0]
}

#[inline]
fn opposite_slot(t: [usize; 4], face: [usize; 3]) -> usize {
    for (k, &x) in t.iter().enumerate() {
        if x != face[0] && x != face[1] && x != face[2] {
            return k;
        }
    }
    0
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
        let mut state = ImproveState::default();
        // Interleave contractions, topology flips, and constrained smoothing.
        for _ in 0..4 {
            let mut changed = self.contract(tags, budget, &mut travel, &mut state);
            changed |= self.remove_edges(0.25, &mut state) > 0;
            changed |= self.face_swaps(0.25, &mut state) > 0;
            changed |= self.smooth(tags, budget, &mut travel, 0.2, &mut state);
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
        let mut state = ImproveState::default();
        let sweep_target = target.max(0.25);
        for _ in 0..4 {
            let mut changed = self.contract(tags, budget, &mut travel, &mut state);
            changed |= self.remove_edges(sweep_target, &mut state) > 0;
            changed |= self.face_swaps(sweep_target, &mut state) > 0;
            changed |= self.smooth(tags, budget, &mut travel, target, &mut state);
            if !changed || state.quality_stats(self, target).0 >= target {
                break;
            }
        }
        let max_new_points = (self.points.len() / 20).clamp(64, 2000);
        let initial_points = self.points.len();
        for _ in 0..4 {
            let (before_min, before_poor) = state.quality_stats(self, target);
            if before_min >= target
                || self.points.len().saturating_sub(initial_points) >= max_new_points
            {
                break;
            }
            let remaining = max_new_points.saturating_sub(self.points.len() - initial_points);
            let previous = self.clone();
            if self.split_poor_edges(target, tags, &mut travel, remaining, &mut state) == 0 {
                break;
            }
            self.remove_edges(sweep_target, &mut state);
            self.face_swaps(sweep_target, &mut state);
            self.smooth(tags, budget, &mut travel, target, &mut state);
            self.contract(tags, budget, &mut travel, &mut state);
            self.remove_edges(sweep_target, &mut state);
            self.smooth(tags, budget, &mut travel, target, &mut state);
            let (min, poor) = state.quality_stats(self, target);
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

    fn contract(
        &mut self,
        tags: &[u32],
        budget: f64,
        travel: &mut [f64],
        state: &mut ImproveState,
    ) -> bool {
        let n = self.points.len();
        let mut any_changed = false;
        let mut seen_edges: FastHashSet<(usize, usize)> = FastHashSet::default();
        let mut candidates: Vec<(f64, usize, usize)> = Vec::new();
        let mut map: Vec<usize> = Vec::with_capacity(n);
        let mut busy: Vec<bool> = vec![false; n];
        let mut prev_busy: Vec<bool> = vec![false; n];
        let mut tet_edge_buf: Vec<([usize; 4], u32)> = Vec::with_capacity(16);
        let mut tet_v_buf: Vec<([usize; 4], u32)> = Vec::with_capacity(32);
        let mut surf_edge_buf: Vec<([usize; 3], u32)> = Vec::with_capacity(8);
        let mut surf_v_buf: Vec<([usize; 3], u32)> = Vec::with_capacity(16);

        // Rebuild adjacency between disjoint batches. No two accepted
        // changes in a batch can alter the same vertex star.
        // An edge whose endpoints were both non-busy in the previous round
        // has unchanged vertex stars, surface stars, and travel, so it cannot
        // succeed in the next round.
        for round in 0..32 {
            state.ensure_q3(self);
            seen_edges.clear();
            candidates.clear();
            for (tid, t) in self.tetrahedra.iter().enumerate() {
                if state.tet_q3[tid] >= CONTRACT_Q3_LIMIT {
                    continue;
                }
                for i in 1..4 {
                    for j in 0..i {
                        let (a, b) = (t[i].min(t[j]), t[i].max(t[j]));
                        if (round == 0 || prev_busy[a] || prev_busy[b]) && seen_edges.insert((a, b))
                        {
                            candidates.push((norm(sub(self.points[a], self.points[b])), a, b));
                        }
                    }
                }
            }
            if candidates.is_empty() {
                break;
            }
            state.v2c.ensure(&self.tetrahedra, n);
            state.v2f.ensure(&self.surface, n);
            candidates
                .sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));

            map.clear();
            map.extend(0..n);
            busy.fill(false);
            let mut changed = false;

            for &(length, a, b) in &candidates {
                if busy[a] || busy[b] {
                    continue;
                }
                for (u, v) in [(a, b), (b, a)] {
                    let faces_u = state.v2f.get(u);
                    let faces_v = state.v2f.get(v);
                    let surface_to_interior = !faces_u.is_empty() && faces_v.is_empty();
                    if !faces_u.is_empty() && travel[u] + length > budget {
                        continue;
                    }
                    if surface_to_interior && !curved_single_tag(self, faces_u, tags) {
                        continue;
                    }
                    if !passes(self, state.v2c.get(u), faces_u, u, v, &state.tet_q3)
                        || !link(
                            &self.tetrahedra,
                            &state.v2c,
                            |i| self.regions[i],
                            u,
                            v,
                            &mut tet_edge_buf,
                            &mut tet_v_buf,
                        )
                        || (!surface_to_interior
                            && !link(
                                &self.surface,
                                &state.v2f,
                                |i| tags[self.surface_parents[i]],
                                u,
                                v,
                                &mut surf_edge_buf,
                                &mut surf_v_buf,
                            ))
                    {
                        continue;
                    }
                    if surface_to_interior {
                        travel[v] = travel[u] + length;
                    } else if !faces_u.is_empty() {
                        travel[v] = travel[v].max(travel[u] + length);
                    }
                    for &t in state.v2c.get(u).iter().chain(state.v2c.get(v)) {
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
            remap_tets_with_q3(
                &self.points,
                &mut self.tetrahedra,
                &mut self.regions,
                &mut state.tet_q3,
                &map,
            );
            state.v2c.valid = false;
            if remap_surface(&mut self.surface, &mut self.surface_parents, &map) {
                state.v2f.valid = false;
                state.surf_edges_valid = false;
            }
            std::mem::swap(&mut prev_busy, &mut busy);
        }
        if any_changed {
            state.mark_all_dirty();
        }
        any_changed
    }
}

// The sine of the smallest angle is the doubled area divided by
// the product of the two longest sides.
#[inline]
fn triangle_score(p: [Point; 3]) -> f64 {
    let mut a = norm(sub(p[0], p[1]));
    let mut b = norm(sub(p[1], p[2]));
    let mut c = norm(sub(p[2], p[0]));
    if a > b {
        std::mem::swap(&mut a, &mut b);
    }
    if b > c {
        std::mem::swap(&mut b, &mut c);
    }
    norm(normal(p)) / (c * b)
}

#[inline]
fn project(mut d: Point, basis: &[Point]) -> Point {
    for &axis in basis {
        let c = dot(d, axis);
        d = std::array::from_fn(|i| d[i] - c * axis[i]);
    }
    d
}

#[inline]
fn push_unit_fixed(list: &mut [Point; 8], len: &mut usize, v: Point) {
    let norm_v = norm(v);
    if norm_v > 1e-12 && *len < list.len() {
        list[*len] = v.map(|x| x / norm_v);
        *len += 1;
    }
}

impl Partition {
    fn smooth(
        &mut self,
        tags: &[u32],
        budget: f64,
        travel: &mut [f64],
        target: f64,
        state: &mut ImproveState,
    ) -> bool {
        let n = self.points.len();
        state.ensure_q3(self);
        let mut active = vec![false; n];
        let mut any_active = false;
        for (tid, t) in self.tetrahedra.iter().enumerate() {
            if state.tet_q3[tid] < SMOOTH_Q3_LIMIT {
                any_active = true;
                for &v in t {
                    active[v] = true;
                }
            }
        }
        if !any_active {
            return false;
        }
        state.v2c.ensure(&self.tetrahedra, n);
        state.v2f.ensure(&self.surface, n);
        state.ensure_dirty_len(n);
        let mut next_active = vec![false; n];
        let mut any_moved = false;
        for _ in 0..8 {
            next_active.fill(false);
            let mut moved = false;
            for i in 0..n {
                if !active[i] {
                    continue;
                }
                let incident = state.v2c.get(i);
                let inc_faces = state.v2f.get(i);
                if incident.is_empty() || (!inc_faces.is_empty() && travel[i] >= budget) {
                    continue;
                }
                let mut worst_q3 = f64::INFINITY;
                let mut worst_cell = incident[0];
                for &c in incident {
                    let q3 = state.tet_q3[c];
                    if q3 < worst_q3 {
                        worst_q3 = q3;
                        worst_cell = c;
                    }
                }
                if worst_q3 >= SMOOTH_Q3_LIMIT {
                    continue;
                }
                let limit = if inc_faces.is_empty() {
                    f64::INFINITY
                } else {
                    budget - travel[i]
                };
                let next = self.relocate(
                    i, incident, inc_faces, tags, limit, target, worst_q3, worst_cell,
                );
                let dist = norm(sub(next, self.points[i]));
                if dist > 0. {
                    if !inc_faces.is_empty() {
                        travel[i] += dist;
                    }
                    self.points[i] = next;
                    moved = true;
                    any_moved = true;
                    for &c in incident {
                        state.tet_q3[c] = tet_quality_cubed(&self.points, self.tetrahedra[c]);
                        for &v in &self.tetrahedra[c] {
                            next_active[v] = true;
                            state.rem_dirty_v[v] = true;
                            state.fs_dirty_v[v] = true;
                        }
                    }
                }
            }
            if !moved {
                break;
            }
            std::mem::swap(&mut active, &mut next_active);
        }
        any_moved
    }

    #[allow(clippy::too_many_arguments)]
    fn relocate(
        &self,
        v: usize,
        cells: &[usize],
        faces: &[usize],
        tags: &[u32],
        limit: f64,
        target: f64,
        initial_worst_q3: f64,
        initial_worst_cell: usize,
    ) -> Point {
        let origin = self.points[v];
        let mut best = if initial_worst_q3.is_normal() || initial_worst_q3 == 0.0 {
            initial_worst_q3.cbrt()
        } else {
            let (det, s) =
                det_and_edge_sum(self.tetrahedra[initial_worst_cell].map(|j| self.points[j]));
            quality_from_det_s(det, s)
        };
        if best >= 0.35 {
            return origin;
        }

        // Build power-bisector constraints first so 4-grain junctions return immediately.
        let owner = self.regions[cells[0]] as usize;
        let mut power_basis = [[0.0; 3]; 3];
        let mut power_len = 0usize;
        let add_constraint = |basis: &mut [[f64; 3]; 3], len: &mut usize, n: Point| {
            if *len >= 3 {
                return;
            }
            let d = project(n, &basis[..*len]);
            let norm_d = norm(d);
            if norm_d > 1e-10 * norm(n) {
                basis[*len] = d.map(|x| x / norm_d);
                *len += 1;
            }
        };
        for &i in cells {
            add_constraint(
                &mut power_basis,
                &mut power_len,
                sub(self.sites[self.regions[i] as usize], self.sites[owner]),
            );
            if power_len >= 3 {
                return origin;
            }
        }

        let mut old_face_normals: Vec<Point> = Vec::with_capacity(faces.len());
        let mut face_opp: Vec<([Point; 2], f64, Point)> = Vec::with_capacity(faces.len());
        let mut old_tri_min = 1_f64;
        for &fi in faces {
            let f = self.surface[fi];
            let fp = f.map(|j| self.points[j]);
            let n = normal(fp);
            old_face_normals.push(n);
            old_tri_min = old_tri_min.min(triangle_score(fp));
            // Store the two non-`v` vertices ordered so `cross(p1 - p, p2 - p)` has same orientation as `normal(f)`.
            let (p1, p2) = if f[0] == v {
                (fp[1], fp[2])
            } else if f[1] == v {
                (fp[2], fp[0])
            } else {
                (fp[0], fp[1])
            };
            face_opp.push(([p1, p2], norm(sub(p2, p1)), n));
        }
        let tri_floor = old_tri_min.min(0.1);

        let mut tangent_basis = power_basis;
        let mut tangent_len = power_len;
        if !faces.is_empty() {
            let mut patches: Vec<(u32, Point)> = Vec::with_capacity(4);
            for (idx, &fi) in faces.iter().enumerate() {
                let tag = tags[self.surface_parents[fi]];
                let n = old_face_normals[idx];
                if let Some(entry) = patches.iter_mut().find(|(t, _)| *t == tag) {
                    for (dst, &src) in entry.1.iter_mut().zip(&n) {
                        *dst += src;
                    }
                } else {
                    patches.push((tag, n));
                }
            }
            patches.sort_unstable_by_key(|&(t, _)| t);
            for &(_, n) in &patches {
                add_constraint(&mut tangent_basis, &mut tangent_len, n);
            }
        }
        let allow_curved_fallback =
            limit > 0. && !faces.is_empty() && curved_single_tag(self, faces, tags);
        if tangent_len >= 3 && !allow_curved_fallback {
            return origin;
        }

        // Precompute invariant opposite-face geometry for each incident cell once.
        #[derive(Clone, Copy)]
        struct RelocCell {
            pa: Point,
            pb: Point,
            pc: Point,
            det_n: Point,
            opp_edge2: f64,
        }
        impl RelocCell {
            #[inline]
            fn eval(&self, p: Point) -> (f64, f64) {
                let da = sub(p, self.pa);
                let det = -dot(da, self.det_n);
                let db = sub(p, self.pb);
                let dc = sub(p, self.pc);
                let s = self.opp_edge2 + dot(da, da) + dot(db, db) + dot(dc, dc);
                (det, s)
            }
        }

        let mut reloc_cells: Vec<RelocCell> = Vec::with_capacity(cells.len());
        let mut worst_idx = 0usize;
        let mut radius = 0_f64;
        let mut neighbor_sum = [0.; 3];
        let mut neighbor_count = 0usize;
        for (idx, &cid) in cells.iter().enumerate() {
            let t = self.tetrahedra[cid];
            if cid == initial_worst_cell {
                worst_idx = idx;
            }
            let (ia, ib, ic) = if t[0] == v {
                (t[1], t[2], t[3])
            } else if t[1] == v {
                (t[0], t[3], t[2])
            } else if t[2] == v {
                (t[0], t[1], t[3])
            } else {
                (t[0], t[2], t[1])
            };
            let pa = self.points[ia];
            let pb = self.points[ib];
            let pc = self.points[ic];
            for p_nb in [pa, pb, pc] {
                radius = radius.max(norm(sub(p_nb, origin)));
                for k in 0..3 {
                    neighbor_sum[k] += p_nb[k];
                }
                neighbor_count += 1;
            }
            let eab = sub(pb, pa);
            let eac = sub(pc, pa);
            let ebc = sub(pc, pb);
            let det_n = cross(eab, eac);
            let opp_edge2 = dot(eab, eab) + dot(eac, eac) + dot(ebc, ebc);
            reloc_cells.push(RelocCell {
                pa,
                pb,
                pc,
                det_n,
                opp_edge2,
            });
        }
        let centroid = neighbor_sum.map(|x| x / neighbor_count.max(1) as f64);
        let mut current = origin;

        let score_above =
            |point: Point, min_needed_q: f64, hint_idx: usize| -> Option<(f64, usize)> {
                let cutoff_q3 = min_needed_q * min_needed_q * min_needed_q * (1.0 - 1e-12);
                // Evaluate the current bottleneck cell first to reject worsening steps in O(1).
                let first = &reloc_cells[hint_idx];
                let (det0, s0) = first.eval(point);
                if det0 <= 0. {
                    return None;
                }
                let q3_0 = quality_cubed_from_det_s(det0, s0);
                if q3_0 <= cutoff_q3 {
                    return None;
                }
                let mut worst_q3 = q3_0;
                let mut w_idx = hint_idx;
                for (idx, cell) in reloc_cells.iter().enumerate() {
                    if idx == hint_idx {
                        continue;
                    }
                    let (det, s) = cell.eval(point);
                    if det <= 0. {
                        return None;
                    }
                    let q3 = quality_cubed_from_det_s(det, s);
                    if q3 <= cutoff_q3 {
                        return None;
                    }
                    if q3 < worst_q3 {
                        worst_q3 = q3;
                        w_idx = idx;
                    }
                }
                for &([p1, p2], opp_len, old_n) in &face_opp {
                    let e1 = sub(p1, point);
                    let e2 = sub(p2, point);
                    let n = cross(e1, e2);
                    if dot(n, old_n) <= 0. {
                        return None;
                    }
                    let mut a = norm(e1);
                    let mut b = norm(e2);
                    let mut c = opp_len;
                    if a > b {
                        std::mem::swap(&mut a, &mut b);
                    }
                    if b > c {
                        std::mem::swap(&mut b, &mut c);
                    }
                    if norm(n) / (c * b) < tri_floor {
                        return None;
                    }
                }
                let q = if worst_q3.is_normal() || worst_q3 == 0.0 {
                    worst_q3.cbrt()
                } else {
                    let (det, s) = reloc_cells[w_idx].eval(point);
                    quality_from_det_s(det, s)
                };
                (q > min_needed_q).then_some((q, w_idx))
            };

        let search = |basis: &[Point],
                      current: &mut Point,
                      best: &mut f64,
                      worst_idx: &mut usize| {
            if basis.len() >= 3 {
                return;
            }
            let mut free = [[0.0; 3]; 3];
            let mut free_len = 0usize;
            for axis in 0..3 {
                let mut d = [0.; 3];
                d[axis] = 1.;
                let d = project(project(d, basis), &free[..free_len]);
                let len = norm(d);
                if len > 1e-8 {
                    free[free_len] = d.map(|x| x / len);
                    free_len += 1;
                }
            }
            if free_len == 0 {
                return;
            }
            for _ in 0..3 {
                let mut directions = [[0.0; 3]; 8];
                let mut dir_len = free_len;
                directions[..free_len].copy_from_slice(&free[..free_len]);
                if free_len >= 2 {
                    push_unit_fixed(
                        &mut directions,
                        &mut dir_len,
                        std::array::from_fn(|k| free[0][k] + free[1][k]),
                    );
                    push_unit_fixed(
                        &mut directions,
                        &mut dir_len,
                        std::array::from_fn(|k| free[0][k] - free[1][k]),
                    );
                }
                push_unit_fixed(
                    &mut directions,
                    &mut dir_len,
                    project(sub(centroid, *current), basis),
                );
                let wc = &reloc_cells[*worst_idx];
                let n = wc.det_n;
                let sign = if dot(n, sub(*current, wc.pa)) >= 0. {
                    1.
                } else {
                    -1.
                };
                push_unit_fixed(
                    &mut directions,
                    &mut dir_len,
                    project(n.map(|x| sign * x), basis),
                );
                let mut improved = false;
                for fraction in [0.35, 0.15, 0.06, 0.02, 0.006, 0.002] {
                    let step = fraction * radius;
                    for &d in &directions[..dir_len] {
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
                            let Some((q, wi)) = score_above(p, *best + 1e-12, *worst_idx) else {
                                continue;
                            };
                            // Moving along an interface may encounter a third grain.
                            let level = self.power(owner, p);
                            if self.site_bvh.has_power_below(p, level, self.eps) {
                                continue;
                            }
                            *current = p;
                            *best = q;
                            *worst_idx = wi;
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
        search(
            &tangent_basis[..tangent_len],
            &mut current,
            &mut best,
            &mut worst_idx,
        );
        // If a poor element still falls below target on a curved single-tag wall,
        // allow constrained displacement within the remaining travel budget while
        // keeping every incident power bisector exact. Planar faces stay locked.
        if best < target && allow_curved_fallback {
            search(
                &power_basis[..power_len],
                &mut current,
                &mut best,
                &mut worst_idx,
            );
        }
        current
    }
}

/// Optimal max-min triangulation of a polygon `ring` around removed edge `(u, v)`.
/// Prunes any triangle whose cubed quality cannot exceed `min_needed_q3`, and only
/// queries `edge_exists` / `face_exists` after geometry beats the current best.
/// Returns `(min_quality_cubed, tris, tri_count)` where `tris[..tri_count]` holds triangles.
#[allow(clippy::too_many_arguments)]
fn triangulate_ring(
    points: &[Point],
    ring: &[usize],
    u: usize,
    v: usize,
    min_needed_q3: f64,
    edge_exists: &impl Fn(usize, usize) -> bool,
    face_exists: &impl Fn(usize, usize, usize) -> bool,
) -> Option<(f64, [[usize; 3]; 5], usize)> {
    let m = ring.len();
    if !(3..=7).contains(&m) {
        return None;
    }
    let pu = points[u];
    let pv = points[v];
    let mut rpts = [[0.0; 3]; 7];
    let mut u_dist2 = [0.0f64; 7];
    let mut v_dist2 = [0.0f64; 7];
    for i in 0..m {
        let p = points[ring[i]];
        rpts[i] = p;
        let du = sub(pu, p);
        let dv = sub(pv, p);
        u_dist2[i] = dot(du, du);
        v_dist2[i] = dot(dv, dv);
    }

    let mut best = [[0_f64; 8]; 8];
    let mut split = [[usize::MAX; 8]; 8];
    for i in 0..m - 1 {
        best[i][i + 1] = f64::INFINITY;
    }
    for len in 2..m {
        for i in 0..m - len {
            let j = i + len;
            let pa = rpts[i];
            let pc = rpts[j];
            let e_ac = sub(pc, pa);
            let e_ac2 = dot(e_ac, e_ac);
            let du_a = sub(pu, pa);
            let dv_a = sub(pv, pa);

            let mut best_q3 = min_needed_q3;
            let mut best_k = usize::MAX;
            for k in i + 1..j {
                let left = best[i][k];
                let right = best[k][j];
                if left <= best_q3 || right <= best_q3 {
                    continue;
                }
                let pb = rpts[k];
                let e_ab = sub(pb, pa);
                let tri_cross = cross(e_ab, e_ac);
                // det([a, c, b, u]) = -dot(cross(b - a, c - a), u - a)
                let det_u = -dot(tri_cross, du_a);
                if det_u <= 0. {
                    continue;
                }
                // det([a, b, c, v]) = dot(cross(b - a, c - a), v - a)
                let det_v = dot(tri_cross, dv_a);
                if det_v <= 0. {
                    continue;
                }
                let e_bc = sub(pc, pb);
                let tri_edge2 = dot(e_ab, e_ab) + e_ac2 + dot(e_bc, e_bc);
                let s_u = tri_edge2 + u_dist2[i] + u_dist2[k] + u_dist2[j];
                let q3_u = quality_cubed_from_det_s(det_u, s_u);
                if q3_u <= best_q3 {
                    continue;
                }
                let s_v = tri_edge2 + v_dist2[i] + v_dist2[k] + v_dist2[j];
                let q3_v = quality_cubed_from_det_s(det_v, s_v);
                let q3 = q3_u.min(q3_v).min(left).min(right);
                if q3 <= best_q3 {
                    continue;
                }
                if face_exists(ring[i], ring[k], ring[j]) {
                    continue;
                }
                best_q3 = q3;
                best_k = k;
            }
            // Internal chords of the polygon must not duplicate existing mesh edges.
            // Check after geometry so geometrically non-improving chords skip star scans.
            if best_k != usize::MAX && (i == 0 && j == m - 1 || !edge_exists(ring[i], ring[j])) {
                best[i][j] = best_q3;
                split[i][j] = best_k;
            }
        }
    }
    if best[0][m - 1] <= min_needed_q3 {
        return None;
    }
    let mut tris = [[0usize; 3]; 5];
    let mut tri_len = 0usize;
    let mut stack = [(0usize, 0usize); 16];
    let mut top = 1usize;
    stack[0] = (0, m - 1);
    while top > 0 {
        top -= 1;
        let (i, j) = stack[top];
        if j <= i + 1 {
            continue;
        }
        let k = split[i][j];
        if k == usize::MAX {
            return None;
        }
        tris[tri_len] = [ring[i], ring[k], ring[j]];
        tri_len += 1;
        stack[top] = (i, k);
        stack[top + 1] = (k, j);
        top += 2;
    }
    Some((best[0][m - 1], tris, tri_len))
}

impl Partition {
    /// Optimal edge removal around poor interior single-grain edges (`k -> 2k-4`)
    /// and interior 2-grain planar power-bisector edges (`k_a + k_b -> 2k - 4`).
    /// Preserves all vertex coordinates, exterior surface, grain volumes, and power planes.
    fn remove_edges(&mut self, target: f64, state: &mut ImproveState) -> usize {
        let mut total_swaps = 0;
        let target_q3 = target * target * target;
        let n_pts = self.points.len();
        state.ensure_dirty_len(n_pts);
        if state.rem_last_target != target {
            state.rem_full_scan = true;
            state.rem_last_target = target;
        }

        let mut hot: FastHashSet<(usize, usize)> = FastHashSet::default();
        let mut ordered: Vec<(f64, (usize, usize))> = Vec::new();
        let mut removed_edges: FastHashSet<(usize, usize)> = FastHashSet::default();
        let mut added_edges: FastHashSet<(usize, usize)> = FastHashSet::default();
        let mut added_faces: FastHashSet<[usize; 3]> = FastHashSet::default();
        let mut next_dirty_v: Vec<bool> = vec![false; n_pts];

        for _ in 0..6 {
            state.ensure_q3(self);
            hot.clear();
            if state.rem_full_scan {
                let mut any_poor = false;
                for &q3 in &state.tet_q3 {
                    if q3 < target_q3 {
                        any_poor = true;
                        break;
                    }
                }
                if !any_poor {
                    state.rem_full_scan = false;
                    state.rem_dirty_v.fill(false);
                    break;
                }
                state.ensure_surf_edges(self);
                for (tid, t) in self.tetrahedra.iter().enumerate() {
                    if state.tet_q3[tid] >= target_q3 {
                        continue;
                    }
                    for i in 1..4 {
                        for j in 0..i {
                            let e = (t[i].min(t[j]), t[i].max(t[j]));
                            if !state.surf_edges.contains(&e) {
                                hot.insert(e);
                            }
                        }
                    }
                }
                state.v2c.ensure(&self.tetrahedra, n_pts);
            } else {
                if !state.rem_dirty_v[..n_pts].iter().any(|&d| d) {
                    break;
                }
                state.ensure_surf_edges(self);
                state.v2c.ensure(&self.tetrahedra, n_pts);
                let mut seen_tet = vec![false; self.tetrahedra.len()];
                for w in 0..n_pts {
                    if !state.rem_dirty_v[w] {
                        continue;
                    }
                    for &tid in state.v2c.get(w) {
                        if seen_tet[tid] {
                            continue;
                        }
                        seen_tet[tid] = true;
                        let t = self.tetrahedra[tid];
                        for i in 1..4 {
                            for j in 0..i {
                                let e = (t[i].min(t[j]), t[i].max(t[j]));
                                if !state.surf_edges.contains(&e) {
                                    hot.insert(e);
                                }
                            }
                        }
                    }
                }
            }
            if hot.is_empty() {
                state.rem_full_scan = false;
                state.rem_dirty_v.fill(false);
                break;
            }

            ordered.clear();
            ordered.reserve(hot.len());
            for &(u, v) in &hot {
                let su = state.v2c.get(u);
                let sv = state.v2c.get(v);
                let (star, other) = if su.len() <= sv.len() {
                    (su, v)
                } else {
                    (sv, u)
                };
                let mut k = 0usize;
                let mut worst_q3 = f64::INFINITY;
                for &tid in star {
                    if self.tetrahedra[tid].contains(&other) {
                        k += 1;
                        if k > 8 {
                            break;
                        }
                        worst_q3 = worst_q3.min(state.tet_q3[tid]);
                    }
                }
                if (3..=8).contains(&k) && worst_q3 < target_q3 {
                    ordered.push((worst_q3, (u, v)));
                }
            }
            if ordered.is_empty() {
                state.rem_full_scan = false;
                state.rem_dirty_v.fill(false);
                break;
            }
            ordered.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

            let n_start = self.tetrahedra.len();
            let mut used = vec![false; n_start];
            let mut dead = vec![false; n_start];
            let mut pending_writes: Vec<(usize, [usize; 4], u32, f64)> = Vec::new();
            let mut extra_tets: Vec<[usize; 4]> = Vec::new();
            let mut extra_regions: Vec<u32> = Vec::new();
            let mut extra_q3: Vec<f64> = Vec::new();
            removed_edges.clear();
            added_edges.clear();
            added_faces.clear();
            next_dirty_v.fill(false);
            let mut swaps = 0usize;

            let xyz = |t: [usize; 4]| t.map(|i| self.points[i]);

            for &(_, (u, v)) in &ordered {
                let su = state.v2c.get(u);
                let sv = state.v2c.get(v);
                let (star, other) = if su.len() <= sv.len() {
                    (su, v)
                } else {
                    (sv, u)
                };
                let mut incident = [0usize; 8];
                let mut k = 0usize;
                let mut conflict = false;
                for &tid in star {
                    if self.tetrahedra[tid].contains(&other) {
                        if used[tid] || k >= 8 {
                            conflict = true;
                            break;
                        }
                        incident[k] = tid;
                        k += 1;
                    }
                }
                if conflict || !(3..=8).contains(&k) {
                    continue;
                }
                let incident = &incident[..k];
                let mut worst_before_q3 = f64::INFINITY;
                let mut poor_before = 0usize;
                for &tid in incident {
                    let q3 = state.tet_q3[tid];
                    worst_before_q3 = worst_before_q3.min(q3);
                    if q3 < target_q3 {
                        poor_before += 1;
                    }
                }
                if worst_before_q3 >= target_q3 {
                    continue;
                }
                let worst_before = worst_before_q3.cbrt();

                // Build directed link cycle around (u, v) in a small stack array.
                let mut next_arr = [(0usize, 0usize, 0u32); 8];
                let mut next_len = 0usize;
                let mut valid_ring = true;
                for &tid in incident {
                    let t = self.tetrahedra[tid];
                    let mut other_v = [0usize; 2];
                    let mut idx = 0;
                    for x in t {
                        if x != u && x != v {
                            other_v[idx] = x;
                            idx += 1;
                        }
                    }
                    let (mut a, mut b) = (other_v[0], other_v[1]);
                    if determinant(xyz([u, v, a, b])) < 0. {
                        std::mem::swap(&mut a, &mut b);
                    }
                    if next_arr[..next_len].iter().any(|&(ka, _, _)| ka == a) {
                        valid_ring = false;
                        break;
                    }
                    next_arr[next_len] = (a, b, self.regions[tid]);
                    next_len += 1;
                }
                if !valid_ring || next_len != k {
                    continue;
                }
                let start_v = next_arr[..k].iter().map(|&(a, _, _)| a).min().unwrap();
                let mut ring_v = [0usize; 8];
                let mut ring_r = [0u32; 8];
                let mut cur = start_v;
                for slot in 0..k {
                    let Some(&(_, nxt, reg)) = next_arr[..k].iter().find(|&&(a, _, _)| a == cur)
                    else {
                        valid_ring = false;
                        break;
                    };
                    ring_v[slot] = cur;
                    ring_r[slot] = reg;
                    cur = nxt;
                }
                if !valid_ring || cur != start_v {
                    continue;
                }

                // Count region transitions around the cycle.
                let mut transitions = [0usize; 8];
                let mut trans_len = 0usize;
                for i in 0..k {
                    if ring_r[i] != ring_r[(i + k - 1) % k] {
                        transitions[trans_len] = i;
                        trans_len += 1;
                    }
                }

                let edge_exists = |a: usize, b: usize| -> bool {
                    let e = (a.min(b), a.max(b));
                    if added_edges.contains(&e) {
                        true
                    } else if removed_edges.contains(&e) {
                        false
                    } else {
                        state.v2c.has_edge(&self.tetrahedra, e.0, e.1)
                    }
                };
                let face_exists = |a: usize, b: usize, c: usize| -> bool {
                    let f = crate::face_key([a, b, c]);
                    added_faces.contains(&f) || state.v2c.has_face(&self.tetrahedra, a, b, c)
                };

                let mut rep_cells = [([0usize; 4], 0u32, 0.0f64); 12];
                let mut rep_len = 0usize;
                let mut new_edges = [(0usize, 0usize); 20];
                let mut new_edges_len = 0usize;
                let mut new_faces = [[0usize; 3]; 44];
                let mut new_faces_len = 0usize;

                if trans_len == 0 && k <= 7 {
                    // Single-grain interior edge removal (k -> 2k - 4).
                    let reg = ring_r[0];
                    if let Some((q3, tris, tri_len)) = triangulate_ring(
                        &self.points,
                        &ring_v[..k],
                        u,
                        v,
                        worst_before_q3,
                        &edge_exists,
                        &face_exists,
                    ) && q3.cbrt() > worst_before + 1e-12
                    {
                        for &[a, b, c] in &tris[..tri_len] {
                            let cu = [a, c, b, u];
                            let cv = [a, b, c, v];
                            rep_cells[rep_len] = (cu, reg, tet_quality_cubed(&self.points, cu));
                            rep_len += 1;
                            rep_cells[rep_len] = (cv, reg, tet_quality_cubed(&self.points, cv));
                            rep_len += 1;
                            new_faces[new_faces_len] = crate::face_key([a, b, c]);
                            new_faces_len += 1;
                            for (x, y) in [(a, b), (b, c), (c, a)] {
                                new_edges[new_edges_len] = (x.min(y), x.max(y));
                                new_edges_len += 1;
                                new_faces[new_faces_len] = crate::face_key([x, y, u]);
                                new_faces_len += 1;
                                new_faces[new_faces_len] = crate::face_key([x, y, v]);
                                new_faces_len += 1;
                            }
                        }
                    }
                } else if trans_len == 2 {
                    // Two-grain planar power-bisector interface edge removal.
                    let (s1, s2) = (transitions[0], transitions[1]);
                    let r_a = ring_r[s1];
                    let r_b = ring_r[s2];
                    let k_a = (s2 + k - s1) % k;
                    let k_b = k - k_a;
                    if r_a != r_b && (2..=6).contains(&k_a) && (2..=6).contains(&k_b) {
                        let p = ring_v[s1];
                        let q = ring_v[s2];
                        let on_bisector = |node: usize| {
                            (self.power(r_a as usize, self.points[node])
                                - self.power(r_b as usize, self.points[node]))
                            .abs()
                                <= 4. * self.eps
                        };
                        if on_bisector(p) && on_bisector(q) && !edge_exists(p, q) {
                            let mut poly_a = [0usize; 7];
                            for (d, slot) in poly_a.iter_mut().enumerate().take(k_a + 1) {
                                *slot = ring_v[(s1 + d) % k];
                            }
                            let mut poly_b = [0usize; 7];
                            for (d, slot) in poly_b.iter_mut().enumerate().take(k_b + 1) {
                                *slot = ring_v[(s2 + d) % k];
                            }
                            if let Some((qa3, tris_a, len_a)) = triangulate_ring(
                                &self.points,
                                &poly_a[..=k_a],
                                u,
                                v,
                                worst_before_q3,
                                &edge_exists,
                                &face_exists,
                            ) && let Some((qb3, tris_b, len_b)) = triangulate_ring(
                                &self.points,
                                &poly_b[..=k_b],
                                u,
                                v,
                                worst_before_q3,
                                &edge_exists,
                                &face_exists,
                            ) {
                                let q_min = qa3.min(qb3).cbrt();
                                if q_min > worst_before + 1e-12 {
                                    new_edges[new_edges_len] = (p.min(q), p.max(q));
                                    new_edges_len += 1;
                                    new_faces[new_faces_len] = crate::face_key([p, q, u]);
                                    new_faces_len += 1;
                                    new_faces[new_faces_len] = crate::face_key([p, q, v]);
                                    new_faces_len += 1;
                                    for (tris, reg) in
                                        [(&tris_a[..len_a], r_a), (&tris_b[..len_b], r_b)]
                                    {
                                        for &[a, b, c] in tris {
                                            let cu = [a, c, b, u];
                                            let cv = [a, b, c, v];
                                            rep_cells[rep_len] =
                                                (cu, reg, tet_quality_cubed(&self.points, cu));
                                            rep_len += 1;
                                            rep_cells[rep_len] =
                                                (cv, reg, tet_quality_cubed(&self.points, cv));
                                            rep_len += 1;
                                            new_faces[new_faces_len] = crate::face_key([a, b, c]);
                                            new_faces_len += 1;
                                            for (x, y) in [(a, b), (b, c), (c, a)] {
                                                new_edges[new_edges_len] = (x.min(y), x.max(y));
                                                new_edges_len += 1;
                                                new_faces[new_faces_len] =
                                                    crate::face_key([x, y, u]);
                                                new_faces_len += 1;
                                                new_faces[new_faces_len] =
                                                    crate::face_key([x, y, v]);
                                                new_faces_len += 1;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                if rep_len == 0 {
                    continue;
                }
                let poor_after = rep_cells[..rep_len]
                    .iter()
                    .filter(|&&(_, _, q3)| q3 < target_q3)
                    .count();
                // Do not increase the number of cells below target.
                if poor_after > poor_before {
                    continue;
                }
                for (slot, &(cell, reg, q3)) in rep_cells[..rep_len].iter().enumerate() {
                    if slot < k {
                        pending_writes.push((incident[slot], cell, reg, q3));
                    } else {
                        extra_tets.push(cell);
                        extra_regions.push(reg);
                        extra_q3.push(q3);
                    }
                }
                for &tid in &incident[rep_len.min(k)..] {
                    dead[tid] = true;
                }
                for &tid in incident {
                    used[tid] = true;
                }
                next_dirty_v[u] = true;
                next_dirty_v[v] = true;
                state.fs_dirty_v[u] = true;
                state.fs_dirty_v[v] = true;
                for &rv in &ring_v[..k] {
                    next_dirty_v[rv] = true;
                    state.fs_dirty_v[rv] = true;
                }
                added_edges.remove(&(u, v));
                removed_edges.insert((u, v));
                for &e in &new_edges[..new_edges_len] {
                    removed_edges.remove(&e);
                    added_edges.insert(e);
                }
                for &f in &new_faces[..new_faces_len] {
                    added_faces.insert(f);
                }
                swaps += 1;
            }

            state.rem_full_scan = false;
            if swaps == 0 {
                state.rem_dirty_v.fill(false);
                break;
            }
            for (tid, cell, reg, q3) in pending_writes {
                self.tetrahedra[tid] = cell;
                self.regions[tid] = reg;
                state.tet_q3[tid] = q3;
            }
            if dead.iter().any(|&d| d) {
                let mut write = 0;
                for (read, &is_dead) in dead.iter().enumerate().take(n_start) {
                    if !is_dead {
                        self.tetrahedra[write] = self.tetrahedra[read];
                        self.regions[write] = self.regions[read];
                        state.tet_q3[write] = state.tet_q3[read];
                        write += 1;
                    }
                }
                self.tetrahedra.truncate(write);
                self.regions.truncate(write);
                state.tet_q3.truncate(write);
            }
            self.tetrahedra.extend(extra_tets);
            self.regions.extend(extra_regions);
            state.tet_q3.extend(extra_q3);
            state.v2c.valid = false;
            state.rem_dirty_v[..n_pts].copy_from_slice(&next_dirty_v);
            total_swaps += swaps;
        }
        total_swaps
    }

    fn face_swaps(&mut self, target: f64, state: &mut ImproveState) -> usize {
        let mut total = 0;
        let target_q3 = target * target * target;
        let n_pts = self.points.len();
        state.ensure_dirty_len(n_pts);
        if state.fs_last_target != target {
            state.fs_full_scan = true;
            state.fs_last_target = target;
        }

        let mut seed_tets: Vec<usize> = Vec::new();
        let mut cand_faces: Vec<(usize, usize, usize, usize, [usize; 3])> = Vec::new();
        let mut added_edges: FastHashSet<(usize, usize)> = FastHashSet::default();
        let mut next_dirty_v: Vec<bool> = vec![false; n_pts];

        for _ in 0..4 {
            state.ensure_q3(self);
            seed_tets.clear();
            let full = state.fs_full_scan;
            if full {
                for (tid, &q3) in state.tet_q3.iter().enumerate() {
                    if q3 < target_q3 {
                        seed_tets.push(tid);
                    }
                }
                if seed_tets.is_empty() {
                    state.fs_full_scan = false;
                    state.fs_dirty_v.fill(false);
                    break;
                }
                state.v2c.ensure(&self.tetrahedra, n_pts);
            } else {
                if !state.fs_dirty_v[..n_pts].iter().any(|&d| d) {
                    break;
                }
                state.v2c.ensure(&self.tetrahedra, n_pts);
                let mut seen_tet = vec![false; self.tetrahedra.len()];
                for w in 0..n_pts {
                    if !state.fs_dirty_v[w] {
                        continue;
                    }
                    for &tid in state.v2c.get(w) {
                        if !seen_tet[tid] {
                            seen_tet[tid] = true;
                            seed_tets.push(tid);
                        }
                    }
                }
                if seed_tets.is_empty() {
                    state.fs_dirty_v.fill(false);
                    break;
                }
            }

            cand_faces.clear();
            for &p in &seed_tets {
                let tp = self.tetrahedra[p];
                let reg_p = self.regions[p];
                let p_poor = state.tet_q3[p] < target_q3;
                for k in 0..4 {
                    let face_p = [tp[(k + 1) % 4], tp[(k + 2) % 4], tp[(k + 3) % 4]];
                    let Some(q) = state.v2c.other_tet_across_face(&self.tetrahedra, p, face_p)
                    else {
                        continue;
                    };
                    if self.regions[q] != reg_p {
                        continue;
                    }
                    let q_poor = state.tet_q3[q] < target_q3;
                    if !p_poor && !q_poor {
                        continue;
                    }
                    if full && p < q && q_poor {
                        continue;
                    }
                    if p > q {
                        let v = opposite_vertex(self.tetrahedra[q], face_p);
                        cand_faces.push((p, k, q, v, face_p));
                    } else {
                        let tq = self.tetrahedra[q];
                        let k_q = opposite_slot(tq, face_p);
                        let face_q = [tq[(k_q + 1) % 4], tq[(k_q + 2) % 4], tq[(k_q + 3) % 4]];
                        cand_faces.push((q, k_q, p, tp[k], face_q));
                    }
                }
            }
            if cand_faces.is_empty() {
                state.fs_full_scan = false;
                state.fs_dirty_v.fill(false);
                break;
            }
            cand_faces.sort_unstable_by_key(|&(i, k, _, _, _)| (i, k));
            if !full {
                cand_faces.dedup_by_key(|entry| (entry.0, entry.1));
            }

            let start = self.tetrahedra.len();
            let mut used = vec![false; start];
            added_edges.clear();
            next_dirty_v.fill(false);
            type PendingSwap = (usize, usize, [[usize; 4]; 3], [f64; 3], u32);
            let mut pending: Vec<PendingSwap> = Vec::new();
            let xyz = |t: [usize; 4]| t.map(|i| self.points[i]);

            for &(i, k, j, v, face) in &cand_faces {
                if used[i] || used[j] {
                    continue;
                }
                let u = self.tetrahedra[i][k];
                let uv = (u.min(v), u.max(v));
                let qi = state.tet_q3[i];
                let qj = state.tet_q3[j];
                let worst_q3 = qi.min(qj);
                if worst_q3 >= target_q3 {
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
                let mut next_q3 = [0.0f64; 3];
                let mut ok = true;
                for (slot, &cell) in next.iter().enumerate() {
                    let (det, s) = det_and_edge_sum(xyz(cell));
                    if det <= 0. {
                        ok = false;
                        break;
                    }
                    let q3 = quality_cubed_from_det_s(det, s);
                    if q3 <= worst_q3 {
                        ok = false;
                        break;
                    }
                    next_q3[slot] = q3;
                }
                if !ok {
                    continue;
                }
                // A better local minimum alone can still increase the
                // number of elements below the requested threshold.
                let poor_after = next_q3.iter().filter(|&&q| q < target_q3).count();
                let poor_before = usize::from(qi < target_q3) + usize::from(qj < target_q3);
                if poor_after >= poor_before {
                    continue;
                }
                // Check edge existence last so geometrically rejected cavities skip star scans.
                if added_edges.contains(&uv) || state.v2c.has_edge(&self.tetrahedra, uv.0, uv.1) {
                    continue;
                }
                added_edges.insert(uv);
                used[i] = true;
                used[j] = true;
                for vert in [u, v, a, b, c] {
                    next_dirty_v[vert] = true;
                    state.rem_dirty_v[vert] = true;
                }
                pending.push((i, j, next, next_q3, self.regions[i]));
            }

            state.fs_full_scan = false;
            if pending.is_empty() {
                state.fs_dirty_v.fill(false);
                break;
            }
            for (i, j, next, next_q3, reg) in pending {
                self.tetrahedra[i] = next[0];
                self.tetrahedra[j] = next[1];
                self.tetrahedra.push(next[2]);
                self.regions.push(reg);
                state.tet_q3[i] = next_q3[0];
                state.tet_q3[j] = next_q3[1];
                state.tet_q3.push(next_q3[2]);
                total += 1;
            }
            state.v2c.valid = false;
            state.fs_dirty_v[..n_pts].copy_from_slice(&next_dirty_v);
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
        state: &mut ImproveState,
    ) -> usize {
        if max_splits == 0 {
            return 0;
        }
        state.ensure_q3(self);
        let target_q3 = target * target * target;
        let mut poor_tets: Vec<(f64, usize)> = state
            .tet_q3
            .iter()
            .enumerate()
            .filter_map(|(tid, &q3)| (q3 < target_q3).then_some((q3, tid)))
            .collect();
        if poor_tets.is_empty() {
            return 0;
        }
        poor_tets.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

        state.ensure_surf_edges(self);
        state.v2c.ensure(&self.tetrahedra, self.points.len());

        let mut used_tet = vec![false; self.tetrahedra.len()];
        let mut inc_buf: Vec<usize> = Vec::with_capacity(16);
        let mut best_inc: Vec<usize> = Vec::with_capacity(16);
        let mut pending_splits: Vec<(usize, usize, usize, Vec<usize>)> = Vec::new();
        let mut splits = 0usize;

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
                    if state.surf_edges.contains(&e) {
                        continue;
                    }
                    state
                        .v2c
                        .collect_edge_cells(&self.tetrahedra, e.0, e.1, &mut inc_buf);
                    if inc_buf.is_empty() || inc_buf.iter().any(|&c| used_tet[c]) {
                        continue;
                    }
                    let mut r0 = None;
                    let mut r1 = None;
                    let mut too_many = false;
                    for &c in &inc_buf {
                        let r = self.regions[c];
                        if r0.is_none() || r0 == Some(r) {
                            r0 = Some(r);
                        } else if r1.is_none() || r1 == Some(r) {
                            r1 = Some(r);
                        } else {
                            too_many = true;
                            break;
                        }
                    }
                    if too_many {
                        continue;
                    }
                    let n_regs = usize::from(r0.is_some()) + usize::from(r1.is_some());
                    let len = norm(sub(self.points[e.0], self.points[e.1]));
                    if best.is_none_or(|(br, bl, _)| n_regs < br || (n_regs == br && len > bl)) {
                        best = Some((n_regs, len, e));
                        best_inc.clear();
                        best_inc.extend_from_slice(&inc_buf);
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
            for &c in &best_inc {
                used_tet[c] = true;
            }
            pending_splits.push((a, b, m, best_inc.clone()));
            splits += 1;
        }

        if splits > 0 {
            let mut new_vertex_cells: Vec<(usize, Vec<usize>)> =
                Vec::with_capacity(pending_splits.len());
            for (a, b, m, inc) in pending_splits {
                let mut m_cells = Vec::with_capacity(inc.len() * 2);
                m_cells.extend_from_slice(&inc);
                for &c in &inc {
                    let old = self.tetrahedra[c];
                    let reg = self.regions[c];
                    let t1 = old.map(|x| if x == b { m } else { x });
                    let t2 = old.map(|x| if x == a { m } else { x });
                    let new_tid = self.tetrahedra.len();
                    self.tetrahedra[c] = t1;
                    self.tetrahedra.push(t2);
                    self.regions.push(reg);
                    state.tet_q3[c] = tet_quality_cubed(&self.points, t1);
                    state.tet_q3.push(tet_quality_cubed(&self.points, t2));
                    m_cells.push(new_tid);
                }
                new_vertex_cells.push((m, m_cells));
            }
            state.v2c.valid = false;
            state.v2f.extend_empty(self.points.len());
            state.mark_all_dirty();

            for (m, m_cells) in new_vertex_cells {
                let mut worst_q3 = f64::INFINITY;
                let mut worst_cell = m_cells[0];
                for &c in &m_cells {
                    let q3 = state.tet_q3[c];
                    if q3 < worst_q3 {
                        worst_q3 = q3;
                        worst_cell = c;
                    }
                }
                if worst_q3 < SMOOTH_Q3_LIMIT {
                    let next = self.relocate(
                        m,
                        &m_cells,
                        &[],
                        tags,
                        f64::INFINITY,
                        target,
                        worst_q3,
                        worst_cell,
                    );
                    if next != self.points[m] {
                        self.points[m] = next;
                        for &c in &m_cells {
                            state.tet_q3[c] = tet_quality_cubed(&self.points, self.tetrahedra[c]);
                        }
                    }
                }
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
        let mut state = ImproveState::default();
        for _ in 0..4 {
            let a = self.remove_edges(target, &mut state);
            let b = self.face_swaps(target, &mut state);
            if a == 0 && b == 0 {
                break;
            }
        }
        self.check()
    }
}
