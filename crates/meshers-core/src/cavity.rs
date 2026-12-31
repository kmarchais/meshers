//! Experimental serial Growing SPR Cavity operation (Marot and Remacle, 2020,
//! algorithm 1, <https://arxiv.org/abs/2008.08508v1>). Input is a conforming Tet4
//! mesh of one material. Boundary coordinates and oriented facets are fixed.
use crate::{Point, Tet, cross, determinant, norm, sub};
use foldhash::fast::RandomState;
use std::cmp::Ordering;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

type Face = [usize; 3];
// Sorted face -> whether its inward orientation is the sorted order.
type Front = BTreeMap<Face, bool>;

#[derive(Clone, Copy)]
struct Score(f64);

impl PartialEq for Score {
    fn eq(&self, other: &Self) -> bool {
        self.0.total_cmp(&other.0).is_eq()
    }
}

impl Eq for Score {}

impl PartialOrd for Score {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Score {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0)
    }
}

#[derive(Clone, Copy)]
enum Undo {
    Opened(Face),
    Closed(Face, bool),
}

fn faces([a, b, c, d]: Tet) -> [Face; 4] {
    [[a, b, c], [a, d, b], [a, c, d], [b, d, c]]
}

fn key([a, b, c]: Face) -> (Face, bool) {
    let mut f = [a, b, c];
    f.sort_unstable();
    (f, (a < b) ^ (b < c) ^ (a < c))
}

/// Signed inradius divided by longest edge, normalized to one for a regular cell.
pub fn gamma(p: [Point; 4]) -> f64 {
    let twice_area: f64 = faces([0, 1, 2, 3])
        .into_iter()
        .map(|[a, b, c]| norm(cross(sub(p[b], p[a]), sub(p[c], p[a]))))
        .sum();
    let longest = (1..4)
        .flat_map(|i| (0..i).map(move |j| norm(sub(p[i], p[j]))))
        .fold(0., f64::max);
    24_f64.sqrt() * determinant(p) / (twice_area * longest)
}

struct Search<'a> {
    points: &'a [Point],
    vertices: &'a [usize],
    remove: Option<[usize; 2]>,
    remaining: usize,
    best: Vec<Tet>,
    floor: f64,
    volume6: f64,
}

impl Search<'_> {
    // Peel a positive tetrahedron from the oriented shell. A matching face
    // disappears, and each new face points into the remaining region.
    fn fill(
        &mut self,
        front: &mut Front,
        closed: &mut HashSet<Face, RandomState>,
        trial: &mut Vec<Tet>,
        worst: f64,
        volume6: f64,
    ) {
        if self.remaining == 0 || worst <= self.floor {
            return;
        }
        self.remaining -= 1;
        let Some((&[a, b, c], &forward)) = front.first_key_value() else {
            if (volume6 - self.volume6).abs() <= 1e-10 * self.volume6
                && self
                    .vertices
                    .iter()
                    .all(|v| trial.iter().any(|t| t.contains(v)))
            {
                self.floor = worst;
                self.best.clone_from(trial);
            }
            return;
        };
        // Bound stack use even for pathological, nearly flat trial fillings.
        if trial.len() >= 96 {
            self.remaining = 0;
            return;
        }
        for &v in self.vertices {
            if self.remaining == 0 {
                break;
            }
            if [a, b, c].contains(&v) {
                continue;
            }
            let tet = if forward { [a, b, c, v] } else { [b, a, c, v] };
            // Edge removal fills each triangle of the equatorial polygon
            // with one cell on each side, each touching exactly one pole.
            if let Some([ra, rb]) = self.remove
                && tet.contains(&ra) == tet.contains(&rb)
            {
                continue;
            }
            let p = tet.map(|i| self.points[i]);
            let det = determinant(p);
            if det <= 0. || !det.is_finite() || volume6 + det > self.volume6 * (1. + 1e-10) {
                continue;
            }
            let q = gamma(p);
            if !q.is_finite() || q <= self.floor {
                continue;
            }
            let mut undo = [Undo::Opened([0; 3]); 4];
            let mut applied = 0;
            let mut ok = true;
            for face in faces(tet) {
                let (f, sign) = key(face);
                if closed.contains(&f) {
                    ok = false;
                    break;
                }
                match front.entry(f) {
                    Entry::Occupied(entry) => {
                        let expected = *entry.get();
                        if sign != expected {
                            ok = false;
                            break;
                        }
                        entry.remove();
                        closed.insert(f);
                        undo[applied] = Undo::Closed(f, expected);
                    }
                    Entry::Vacant(entry) => {
                        entry.insert(!sign);
                        undo[applied] = Undo::Opened(f);
                    }
                }
                applied += 1;
            }
            if ok {
                trial.push(tet);
                self.fill(front, closed, trial, worst.min(q), volume6 + det);
                trial.pop();
            }
            for &action in undo[..applied].iter().rev() {
                match action {
                    Undo::Opened(f) => {
                        front.remove(&f);
                    }
                    Undo::Closed(f, expected) => {
                        closed.remove(&f);
                        front.insert(f, expected);
                    }
                }
            }
        }
    }
}

/// Grow a cavity from one tetrahedron. Replace its cells at the first size
/// where a complete search improves the minimum normalized inradius/longest
/// edge ratio. Returns false without mutation on exhaustion or no improvement.
/// The search budget counts recursive states across all sizes (up to 32 nodes).
/// Cell indices can change. Do not use with internal labels or constrained edges.
///
/// # Errors
/// Rejects invalid seed indices, nonpositive cells and inconsistent face incidence.
/// The caller must supply a conforming single-material mesh.
pub fn improve(
    points: &[Point],
    tets: &mut Vec<Tet>,
    seed: usize,
    budget: usize,
) -> Result<bool, String> {
    tets.get(seed).ok_or("invalid cavity seed")?;
    let index = Index::new(points, tets)?;
    let Some((inside, replacement)) = find_grow(points, tets, &index, seed, budget, None) else {
        return Ok(false);
    };
    for &i in inside.iter().rev() {
        tets.swap_remove(i);
    }
    tets.extend(replacement);
    Ok(true)
}

type Incidence = HashMap<Face, [Option<usize>; 2], RandomState>;

struct Index {
    incidence: Incidence,
    stars: Vec<Vec<usize>>,
    scores: Vec<(f64, f64)>,
}

impl Index {
    fn new(points: &[Point], tets: &[Tet]) -> Result<Self, String> {
        let mut incidence =
            HashMap::with_capacity_and_hasher(tets.len().saturating_mul(2), RandomState::default());
        let mut stars = vec![Vec::new(); points.len()];
        let mut scores = Vec::with_capacity(tets.len());
        for (i, &t) in tets.iter().enumerate() {
            if t.iter().any(|&v| v >= points.len()) {
                return Err("invalid vertex index".into());
            }
            let p = t.map(|v| points[v]);
            let q = gamma(p);
            if !q.is_finite() || q <= 0. {
                return Err("invalid tetrahedron".into());
            }
            for v in t {
                stars[v].push(i);
            }
            scores.push((q, determinant(p)));
            for face in faces(t) {
                let (f, sign) = key(face);
                let owners = incidence.entry(f).or_insert([None, None]);
                if owners[usize::from(sign)].is_some() {
                    return Err("inconsistent tetrahedron faces".into());
                }
                owners[usize::from(sign)] = Some(i);
            }
        }

        Ok(Self {
            incidence,
            scores,
            stars,
        })
    }

    fn is_boundary_face(&self, f: &Face) -> bool {
        let owners = self.incidence[f];
        owners[0].is_some() ^ owners[1].is_some()
    }

    fn boundary_vertices(&self, n_points: usize) -> Vec<bool> {
        let mut boundary = vec![false; n_points];
        for (f, owners) in &self.incidence {
            if owners[0].is_some() ^ owners[1].is_some() {
                for &v in f {
                    boundary[v] = true;
                }
            }
        }
        boundary
    }

    fn remove_star(star: &mut Vec<usize>, cell: usize) {
        if let Some(pos) = star.iter().position(|&c| c == cell) {
            star.swap_remove(pos);
        }
    }

    fn rename_star(star: &mut [usize], from: usize, to: usize) {
        if let Some(slot) = star.iter_mut().find(|c| **c == from) {
            *slot = to;
        }
    }
}

// Compare only the edited cells. Outside the cavity the distribution is
// unchanged. Account for a change in rank when the cell count changes.
#[derive(Clone, Copy)]
struct Limits {
    target: f64,
    percentile: f64,
    below_percentile: usize,
    cells: usize,
}

impl Limits {
    fn accepts(self, before: impl Iterator<Item = f64>, after: impl Iterator<Item = f64>) -> bool {
        let count = |[n, bad, low]: [usize; 3], q: f64| {
            [
                n + 1,
                bad + usize::from(q < self.target),
                low + usize::from(q < self.percentile),
            ]
        };
        let [removed, bad, low] = before.fold([0; 3], count);
        let [added, new_bad, new_low] = after.fold([0; 3], count);
        new_bad <= bad
            && self.below_percentile - low + new_low <= (self.cells - removed + added) / 100
    }
}

struct ScoreTracker {
    target: f64,
    bad: BTreeSet<(Score, usize)>,
    low: Option<(f64, BTreeSet<(Score, usize)>)>,
}

impl ScoreTracker {
    fn new(scores: &[(f64, f64)], target: f64) -> Self {
        let mut bad = BTreeSet::new();
        for (i, &(q, _)) in scores.iter().enumerate() {
            if q < target {
                bad.insert((Score(q), i));
            }
        }
        Self {
            target,
            bad,
            low: None,
        }
    }

    fn insert(&mut self, cell: usize, q: f64) {
        if q < self.target {
            self.bad.insert((Score(q), cell));
        }
        if let Some((cap, low)) = &mut self.low
            && q <= *cap
        {
            low.insert((Score(q), cell));
        }
    }

    fn remove(&mut self, cell: usize, q: f64) {
        if q < self.target {
            self.bad.remove(&(Score(q), cell));
        }
        if let Some((cap, low)) = &mut self.low
            && q <= *cap
        {
            low.remove(&(Score(q), cell));
        }
    }

    fn limits(&mut self, scores: &[(f64, f64)]) -> Limits {
        let cells = scores.len();
        let k = cells / 100;
        if self.bad.len() > k {
            return Self::limits_from_prefix(&self.bad, k, self.target, cells);
        }
        if self.low.as_ref().is_none_or(|(_, set)| set.len() <= k) {
            let mut all: Vec<f64> = scores.iter().map(|s| s.0).collect();
            let cap_idx = (k + 128).min(cells - 1);
            let cap = *all.select_nth_unstable_by(cap_idx, f64::total_cmp).1;
            let mut low = BTreeSet::new();
            for (i, &(q, _)) in scores.iter().enumerate() {
                if q <= cap {
                    low.insert((Score(q), i));
                }
            }
            self.low = Some((cap, low));
        }
        let (_, low) = self.low.as_ref().unwrap();
        Self::limits_from_prefix(low, k, self.target, cells)
    }

    fn limits_from_prefix(
        set: &BTreeSet<(Score, usize)>,
        k: usize,
        target: f64,
        cells: usize,
    ) -> Limits {
        let mut below_percentile = 0;
        let mut prev = f64::NEG_INFINITY;
        let mut percentile = 0.0;
        for (idx, &(Score(q), _)) in set.iter().enumerate() {
            if idx == k {
                percentile = q;
                if q > prev {
                    below_percentile = idx;
                }
                break;
            }
            if q > prev {
                below_percentile = idx;
                prev = q;
            }
        }
        Limits {
            target,
            percentile,
            below_percentile,
            cells,
        }
    }
}

fn find_grow(
    points: &[Point],
    tets: &[Tet],
    index: &Index,
    seed: usize,
    mut budget: usize,
    limits: Option<Limits>,
) -> Option<(Vec<usize>, Vec<Tet>)> {
    let mut vertices = BTreeSet::from(tets[seed]);
    let Index {
        incidence,
        scores,
        stars,
    } = index;
    let mut inside = BTreeSet::from([seed]);
    let mut inside_vec = Vec::new();
    while vertices.len() < 32 && budget > 0 {
        let mut neighbors = BTreeSet::new();
        for &i in &inside {
            for f in faces(tets[i]) {
                for j in incidence[&key(f).0].into_iter().flatten() {
                    if !inside.contains(&j) {
                        neighbors.insert(j);
                    }
                }
            }
        }
        let mut candidates = BTreeMap::<usize, (usize, f64)>::new();
        for j in neighbors {
            for v in tets[j].iter().filter(|v| !vertices.contains(*v)) {
                let entry = candidates.entry(*v).or_default();
                entry.0 += 1;
                entry.1 += scores[j].0;
            }
        }
        let Some((v, _)) = candidates
            .into_iter()
            .min_by(|(_, a), (_, b)| b.0.cmp(&a.0).then(a.1.total_cmp(&b.1)))
        else {
            break;
        };
        vertices.insert(v);
        for &i in &stars[v] {
            if tets[i].iter().all(|v| vertices.contains(v)) {
                inside.insert(i);
            }
        }
        inside_vec.clear();
        inside_vec.extend(inside.iter().copied());
        if let Some(best) =
            find_replacement(points, tets, scores, &inside_vec, None, &mut budget, limits)
        {
            return Some((inside_vec, best));
        }
    }
    None
}

fn find_replacement(
    points: &[Point],
    tets: &[Tet],
    scores: &[(f64, f64)],
    inside: &[usize],
    remove: Option<[usize; 2]>,
    budget: &mut usize,
    limits: Option<Limits>,
) -> Option<Vec<Tet>> {
    let mut front = Front::new();
    let mut vertices = Vec::with_capacity(inside.len() * 4);
    let mut floor = f64::INFINITY;
    let mut volume6 = 0.;
    for &i in inside {
        let t = tets[i];
        vertices.extend(t);
        floor = floor.min(scores[i].0);
        volume6 += scores[i].1;
        for face in faces(t) {
            let (f, sign) = key(face);
            if front.remove(&f).is_none() {
                front.insert(f, sign);
            }
        }
    }
    vertices.sort_unstable();
    vertices.dedup();
    let mut search = Search {
        points,
        vertices: &vertices,
        remove,
        remaining: *budget,
        best: vec![],
        floor: floor * (1. + 1e-12),
        volume6,
    };
    let mut closed = HashSet::with_capacity_and_hasher(64, RandomState::default());
    let mut trial = Vec::with_capacity(32);
    search.fill(&mut front, &mut closed, &mut trial, f64::INFINITY, 0.);
    *budget = search.remaining;
    if *budget == 0 || search.best.is_empty() {
        return None;
    }
    if limits.is_some_and(|guard| {
        !guard.accepts(
            inside.iter().map(|&i| scores[i].0),
            search.best.iter().map(|t| gamma(t.map(|v| points[v]))),
        )
    }) {
        return None;
    }
    Some(search.best)
}

fn apply_replacement(
    points: &[Point],
    tets: &mut Vec<Tet>,
    index: &mut Index,
    tracker: &mut ScoreTracker,
    inside: &[usize],
    replacement: Vec<Tet>,
) -> Result<(), String> {
    for &i in inside.iter().rev() {
        let last = tets.len() - 1;
        let old_tet = tets[i];
        let old_q = index.scores[i].0;
        tracker.remove(i, old_q);
        for v in old_tet {
            Index::remove_star(&mut index.stars[v], i);
        }
        for face in faces(old_tet) {
            let (f, sign) = key(face);
            if let Some(owners) = index.incidence.get_mut(&f) {
                owners[usize::from(sign)] = None;
                if owners[0].is_none() && owners[1].is_none() {
                    index.incidence.remove(&f);
                }
            }
        }
        tets.swap_remove(i);
        index.scores.swap_remove(i);
        if i != last {
            let moved_tet = tets[i];
            let moved_q = index.scores[i].0;
            tracker.remove(last, moved_q);
            tracker.insert(i, moved_q);
            for v in moved_tet {
                Index::rename_star(&mut index.stars[v], last, i);
            }
            for face in faces(moved_tet) {
                let (f, sign) = key(face);
                if let Some(owners) = index.incidence.get_mut(&f) {
                    owners[usize::from(sign)] = Some(i);
                }
            }
        }
    }
    for t in replacement {
        if t.iter().any(|&v| v >= points.len()) {
            return Err("invalid vertex index".into());
        }
        let p = t.map(|v| points[v]);
        let q = gamma(p);
        if !q.is_finite() || q <= 0. {
            return Err("invalid tetrahedron".into());
        }
        let det = determinant(p);
        let i = tets.len();
        tets.push(t);
        index.scores.push((q, det));
        tracker.insert(i, q);
        for v in t {
            index.stars[v].push(i);
        }
        for face in faces(t) {
            let (f, sign) = key(face);
            let owners = index.incidence.entry(f).or_insert([None, None]);
            if owners[usize::from(sign)].is_some() {
                return Err("inconsistent tetrahedron faces".into());
            }
            owners[usize::from(sign)] = Some(i);
        }
    }
    Ok(())
}

fn update_smoothed_vertex(
    points: &[Point],
    tets: &[Tet],
    index: &mut Index,
    tracker: &mut ScoreTracker,
    v: usize,
) -> Result<(), String> {
    for &i in &index.stars[v] {
        let old_q = index.scores[i].0;
        tracker.remove(i, old_q);
        let p = tets[i].map(|u| points[u]);
        let q = gamma(p);
        if !q.is_finite() || q <= 0. {
            return Err("invalid tetrahedron".into());
        }
        let det = determinant(p);
        index.scores[i] = (q, det);
        tracker.insert(i, q);
    }
    Ok(())
}

fn smooth(
    points: &mut [Point],
    tets: &[Tet],
    v: usize,
    star: &[usize],
    scores: &[(f64, f64)],
    limits: Limits,
) -> bool {
    let mut neighbors: BTreeSet<_> = star.iter().flat_map(|&i| tets[i]).collect();
    neighbors.remove(&v);
    let origin = points[v];
    let direction: Point = std::array::from_fn(|k| {
        neighbors
            .iter()
            .map(|&i| points[i][k] - origin[k])
            .sum::<f64>()
            / neighbors.len() as f64
    });
    let position = |x: f64| std::array::from_fn(|k| origin[k] + x * direction[k]);
    let evaluate = |x: f64| {
        let p = position(x);
        let mut worst = f64::INFINITY;
        for &i in star {
            let q = gamma(tets[i].map(|i| if i == v { p } else { points[i] }));
            if !q.is_finite() || q <= 0. {
                return 0.;
            }
            worst = worst.min(q);
        }
        worst
    };
    let initial = evaluate(0.);
    let (mut lo, mut hi) = (0., 1.);
    let mut best = (evaluate(1.), 1.);
    let ratio = (5_f64.sqrt() - 1.) / 2.;
    for _ in 0..28 {
        let a = hi - ratio * (hi - lo);
        let b = lo + ratio * (hi - lo);
        let (qa, qb) = (evaluate(a), evaluate(b));
        if qa > qb {
            hi = b;
        } else {
            lo = a;
        }
        if qa > best.0 {
            best = (qa, a);
        }
        if qb > best.0 {
            best = (qb, b);
        }
    }
    if best.0 <= initial * (1. + 1e-10) {
        return false;
    }
    // The unconstrained optimum can move a different cell below target.
    // Backtrack toward the original vertex while the minimum still improves.
    let mut step = best.1;
    for _ in 0..28 {
        let candidate = position(step);
        if limits.accepts(
            star.iter().map(|&j| scores[j].0),
            star.iter()
                .map(|&j| gamma(tets[j].map(|i| if i == v { candidate } else { points[i] }))),
        ) {
            points[v] = candidate;
            return true;
        }
        step *= 0.5;
        if evaluate(step) <= initial * (1. + 1e-10) {
            break;
        }
    }
    false
}

/// Bounded serial variant of the paper's algorithm 2. Try optimized Laplacian
/// smoothing and interior edge removal until stalled, then grow cavities.
/// Maintains adjacency incrementally across edits. Intended for small Tet4
/// patches, without internal labels or constrained edges. Cell IDs can change.
/// Returns the number of accepted edits, limited by `max_edits`. Each edge or
/// growing cavity gets its own search budget. Each accepted edit preserves or
/// improves the first percentile and never increases the count below target. The target is not guaranteed.
///
/// # Errors
/// Invalid input connectivity, orientation or quality target.
pub fn improve_mesh(
    points: &mut [Point],
    tets: &mut Vec<Tet>,
    target: f64,
    max_edits: usize,
    budget: usize,
) -> Result<usize, String> {
    if !(0.0..=1.0).contains(&target) {
        return Err("invalid gamma target".into());
    }
    if max_edits == 0 {
        return Ok(0);
    }
    let mut index = Index::new(points, tets)?;
    let boundary = index.boundary_vertices(points.len());
    let mut tracker = ScoreTracker::new(&index.scores, target);
    let mut tried_stamp = vec![0usize; points.len()];
    let mut edges: HashSet<[usize; 2], RandomState> = HashSet::with_hasher(RandomState::default());

    enum Edit {
        Smooth(usize),
        Replace(Vec<usize>, Vec<Tet>),
    }

    for count in 0..max_edits {
        if tracker.bad.is_empty() {
            return Ok(count);
        }
        let limits = tracker.limits(&index.scores);
        let stamp = count + 1;
        edges.clear();
        let mut accepted = None;
        'scan: for &(_, i) in &tracker.bad {
            let t = tets[i];
            for v in t {
                if !boundary[v] && tried_stamp[v] != stamp {
                    tried_stamp[v] = stamp;
                    if smooth(points, tets, v, &index.stars[v], &index.scores, limits) {
                        accepted = Some(Edit::Smooth(v));
                        break 'scan;
                    }
                }
            }
            for j in 1..4 {
                for &a in &t[..j] {
                    let b = t[j];
                    let edge = [a.min(b), a.max(b)];
                    if !edges.insert(edge) {
                        continue;
                    }
                    let (probe, other) = if index.stars[a].len() <= index.stars[b].len() {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    let mut star_buf = [0usize; 8];
                    let mut star_len = 0usize;
                    let mut overflow = false;
                    for &cell in &index.stars[probe] {
                        if tets[cell].contains(&other) {
                            if star_len == 7 {
                                overflow = true;
                                break;
                            }
                            star_buf[star_len] = cell;
                            star_len += 1;
                        }
                    }
                    if overflow || star_len < 3 {
                        continue;
                    }
                    let star = &mut star_buf[..star_len];
                    if star.iter().any(|&cell| {
                        faces(tets[cell]).iter().any(|f| {
                            f.contains(&a) && f.contains(&b) && index.is_boundary_face(&key(*f).0)
                        })
                    }) {
                        continue;
                    }
                    star.sort_unstable();
                    let mut remaining = budget;
                    if let Some(best) = find_replacement(
                        points,
                        tets,
                        &index.scores,
                        star,
                        Some(edge),
                        &mut remaining,
                        Some(limits),
                    ) {
                        accepted = Some(Edit::Replace(star.to_vec(), best));
                        break 'scan;
                    }
                }
            }
        }
        if accepted.is_none() {
            for &(_, i) in &tracker.bad {
                if let Some((inside, best)) =
                    find_grow(points, tets, &index, i, budget, Some(limits))
                {
                    accepted = Some(Edit::Replace(inside, best));
                    break;
                }
            }
        }
        match accepted {
            Some(Edit::Smooth(v)) => {
                update_smoothed_vertex(points, tets, &mut index, &mut tracker, v)?;
            }
            Some(Edit::Replace(inside, replacement)) => {
                apply_replacement(points, tets, &mut index, &mut tracker, &inside, replacement)?;
            }
            None => return Ok(count),
        }
    }
    Ok(max_edits)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn bipyramid(h: f64) -> ([Point; 5], Vec<Tet>) {
        let s = 3_f64.sqrt() / 2.;
        (
            [
                [1., 0., 0.],
                [-0.5, s, 0.],
                [-0.5, -s, 0.],
                [0., 0., h],
                [0., 0., -h],
            ],
            vec![[0, 1, 2, 3], [1, 0, 2, 4]],
        )
    }
    fn shell(tets: &[Tet]) -> Front {
        let mut f = Front::new();
        for &t in tets {
            for (face, s) in faces(t).map(key) {
                if let Some(old) = f.remove(&face) {
                    assert_ne!(old, s);
                } else {
                    f.insert(face, s);
                }
            }
        }
        f
    }
    #[test]
    fn flips_both_ways_preserving_oriented_skin() {
        let (p, mut t) = bipyramid(0.25);
        let skin = shell(&t);
        let before = gamma(t[0].map(|i| p[i]));
        assert!(improve(&p, &mut t, 0, 500).unwrap());
        assert_eq!(t.len(), 3);
        assert!(t.iter().all(|t| gamma(t.map(|i| p[i])) > before));
        assert_eq!(shell(&t), skin);
        assert!(!improve(&p, &mut t, 0, 500).unwrap());
        let (p, _) = bipyramid(1.);
        assert!(improve(&p, &mut t, 0, 500).unwrap());
        assert_eq!(t.len(), 2);
        assert_eq!(shell(&t), skin);
    }
    #[test]
    fn schedule_smooths_only_the_interior() {
        let mut p = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0.01, 0.01, 0.01],
        ];
        let mut t = faces([0, 1, 2, 3]).map(|[a, b, c]| [a, b, c, 4]).to_vec();
        let original = p;
        let skin = shell(&t);
        assert_eq!(improve_mesh(&mut p, &mut t, 0.35, 1, 100).unwrap(), 1);
        assert_eq!(&p[..4], &original[..4]);
        assert!(p[4][0] > 0.01);
        assert_eq!(shell(&t), skin);
    }
    #[test]
    fn schedule_reaches_cavity_then_removes_edge() {
        let (mut p, mut t) = bipyramid(0.25);
        let skin = shell(&t);
        // The 2-to-3 flip raises minimum gamma from 0.334 to 0.417.
        // At target 1 it adds a third poor cell. At 0.35 it resolves both.
        let original = t.clone();
        assert_eq!(improve_mesh(&mut p, &mut t, 1., 3, 500).unwrap(), 0);
        assert_eq!(t, original);
        assert_eq!(improve_mesh(&mut p, &mut t, 0.35, 3, 500).unwrap(), 1);
        assert_eq!(t.len(), 3);
        let (mut p, _) = bipyramid(1.);
        assert_eq!(improve_mesh(&mut p, &mut t, 1., 3, 500).unwrap(), 1);
        assert_eq!(t.len(), 2);
        assert_eq!(shell(&t), skin);
    }
    #[test]
    fn grows_to_six_vertices_for_a_four_to_four_flip() {
        let p = [
            [1., 0., 0.],
            [0., 1., 0.],
            [-1., 0., 0.],
            [0., -1., 0.],
            [0., 0., -2.],
            [0., 0., 2.],
        ];
        let mut t = vec![[4, 5, 0, 1], [4, 5, 1, 2], [4, 5, 2, 3], [4, 5, 3, 0]];
        let skin = shell(&t);
        let before = gamma(t[0].map(|i| p[i]));
        assert!(improve(&p, &mut t, 0, 500).unwrap());
        assert_eq!(t.len(), 4);
        assert!(t.iter().all(|t| gamma(t.map(|i| p[i])) > before));
        assert_eq!(shell(&t), skin);
    }
    #[test]
    fn failure_is_atomic() {
        let (p, mut t) = bipyramid(0.25);
        let old = t.clone();
        assert!(!improve(&p, &mut t, 0, 1).unwrap());
        assert!(improve(&p, &mut t, 2, 500).is_err());
        assert!(improve(&p[..4], &mut t, 0, 500).is_err());
        assert_eq!(old, t);
    }

    #[test]
    #[ignore]
    fn bench_cavity_baseline_check() {
        fn fnv_u64(hash: &mut u64, x: u64) {
            *hash ^= x;
            *hash = hash.wrapping_mul(0x100000001b3);
        }
        let n = 12usize;
        let m = n + 1;
        let vid = |i: usize, j: usize, k: usize| (i * m + j) * m + k;
        let mut base_pts = Vec::with_capacity(m * m * m);
        for i in 0..m {
            for j in 0..m {
                for k in 0..m {
                    base_pts.push([i as f64, j as f64, k as f64]);
                }
            }
        }
        let mut base_tets = Vec::with_capacity(6 * n * n * n);
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    let v000 = vid(i, j, k);
                    let v100 = vid(i + 1, j, k);
                    let v010 = vid(i, j + 1, k);
                    let v110 = vid(i + 1, j + 1, k);
                    let v001 = vid(i, j, k + 1);
                    let v101 = vid(i + 1, j, k + 1);
                    let v011 = vid(i, j + 1, k + 1);
                    let v111 = vid(i + 1, j + 1, k + 1);
                    base_tets.extend([
                        [v000, v100, v110, v111],
                        [v000, v110, v010, v111],
                        [v000, v010, v011, v111],
                        [v000, v011, v001, v111],
                        [v000, v001, v101, v111],
                        [v000, v101, v100, v111],
                    ]);
                }
            }
        }
        let mut s = 42u64;
        let mut rand = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((s >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0
        };
        for i in 1..n {
            for j in 1..n {
                for k in 1..n {
                    if (i + j + k) % 2 == 0 {
                        let id = vid(i, j, k);
                        base_pts[id][0] += 0.24 * rand();
                        base_pts[id][1] += 0.24 * rand();
                        base_pts[id][2] += 0.24 * rand();
                    }
                }
            }
        }
        let mut times = Vec::new();
        let mut hash = 0xcbf29ce484222325u64;
        let mut edits_out = 0;
        let mut len_out = 0;
        for run in 0..3 {
            let mut p = base_pts.clone();
            let mut t = base_tets.clone();
            let start = std::time::Instant::now();
            let edits = improve_mesh(&mut p, &mut t, 0.48, 80, 256).unwrap();
            let ms = start.elapsed().as_secs_f64() * 1000.0;
            times.push(ms);
            if run == 0 {
                edits_out = edits;
                len_out = t.len();
                for pt in &p {
                    for c in pt {
                        fnv_u64(&mut hash, c.to_bits());
                    }
                }
                for tet in &t {
                    for &v in tet {
                        fnv_u64(&mut hash, v as u64);
                    }
                }
            }
        }
        times.sort_by(f64::total_cmp);
        println!(
            "BENCH cavity_improve_mesh: tets_in={} edits={} tets_out={} median_ms={:.3} all_ms={:.3?} hash={:016x}",
            base_tets.len(),
            edits_out,
            len_out,
            times[1],
            times,
            hash
        );

        // Also benchmark pure cavity backtracking search with large budget
        let worst_seed = (0..base_tets.len())
            .min_by(|&a, &b| {
                gamma(base_tets[a].map(|v| base_pts[v]))
                    .total_cmp(&gamma(base_tets[b].map(|v| base_pts[v])))
            })
            .unwrap();
        let mut stimes = Vec::new();
        let mut shash = 0xcbf29ce484222325u64;
        let mut changed = false;
        for run in 0..5 {
            let mut t = base_tets.clone();
            let start = std::time::Instant::now();
            let ok = improve(&base_pts, &mut t, worst_seed, 20_000).unwrap();
            stimes.push(start.elapsed().as_secs_f64() * 1000.0);
            if run == 0 {
                changed = ok;
                for tet in &t {
                    for &v in tet {
                        fnv_u64(&mut shash, v as u64);
                    }
                }
            }
        }
        stimes.sort_by(f64::total_cmp);
        println!(
            "BENCH cavity_search_improve: seed={} changed={} median_ms={:.3} all_ms={:.3?} hash={:016x}",
            worst_seed, changed, stimes[2], stimes, shash
        );
    }
}
