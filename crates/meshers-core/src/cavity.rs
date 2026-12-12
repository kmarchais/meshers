//! Experimental serial Growing SPR Cavity operation (Marot and Remacle, 2020,
//! algorithm 1, <https://arxiv.org/abs/2008.08508v1>). Input is a conforming Tet4
//! mesh of one material. Boundary coordinates and oriented facets are fixed.
use crate::{Point, Tet, cross, determinant, norm, sub};
use std::collections::{BTreeMap, BTreeSet};

type Face = [usize; 3];
// Sorted face -> whether its inward orientation is the sorted order.
type Front = BTreeMap<Face, bool>;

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
    vertices: &'a BTreeSet<usize>,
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
        front: &Front,
        closed: &BTreeSet<Face>,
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
            if let Some([a, b]) = self.remove
                && tet.contains(&a) == tet.contains(&b)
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
            let mut next = front.clone();
            let mut sealed = closed.clone();
            if !faces(tet).into_iter().all(|face| {
                let (f, sign) = key(face);
                if sealed.contains(&f) {
                    return false;
                }
                if let Some(expected) = next.remove(&f) {
                    sign == expected && sealed.insert(f)
                } else {
                    next.insert(f, !sign);
                    true
                }
            }) {
                continue;
            }
            trial.push(tet);
            self.fill(&next, &sealed, trial, worst.min(q), volume6 + det);
            trial.pop();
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
    Ok(grow(points, tets, &index, seed, budget, None))
}

type Incidence = BTreeMap<Face, Vec<(usize, bool)>>;
struct Index {
    incidence: Incidence,
    stars: Vec<Vec<usize>>,
    scores: Vec<(f64, f64)>,
}

impl Index {
    fn new(points: &[Point], tets: &[Tet]) -> Result<Self, String> {
        let mut incidence = BTreeMap::<Face, Vec<(usize, bool)>>::new();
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
                let owners = incidence.entry(f).or_default();
                if owners.iter().any(|&(_, s)| s == sign) {
                    return Err("inconsistent tetrahedron faces".into());
                }
                owners.push((i, sign));
            }
        }

        Ok(Self {
            incidence,
            scores,
            stars,
        })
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
    fn new(index: &Index, target: f64) -> Self {
        let mut scores: Vec<_> = index.scores.iter().map(|s| s.0).collect();
        let cells = scores.len();
        let percentile = *scores.select_nth_unstable_by(cells / 100, f64::total_cmp).1;
        let below_percentile = scores.iter().filter(|&&q| q < percentile).count();
        Self {
            target,
            percentile,
            below_percentile,
            cells,
        }
    }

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

fn grow(
    points: &[Point],
    tets: &mut Vec<Tet>,
    index: &Index,
    seed: usize,
    mut budget: usize,
    limits: Option<Limits>,
) -> bool {
    let mut vertices = BTreeSet::from(tets[seed]);
    let Index {
        incidence,
        scores,
        stars,
    } = index;
    let mut inside = BTreeSet::from([seed]);
    while vertices.len() < 32 && budget > 0 {
        let mut neighbors = BTreeSet::new();
        for &i in &inside {
            for f in faces(tets[i]) {
                for &(j, _) in &incidence[&key(f).0] {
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
        if replace(points, tets, scores, &inside, None, &mut budget, limits) {
            return true;
        }
    }
    false
}

fn replace(
    points: &[Point],
    tets: &mut Vec<Tet>,
    scores: &[(f64, f64)],
    inside: &BTreeSet<usize>,
    remove: Option<[usize; 2]>,
    budget: &mut usize,
    limits: Option<Limits>,
) -> bool {
    let mut front = Front::new();
    let mut vertices = BTreeSet::new();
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
    let mut search = Search {
        points,
        vertices: &vertices,
        remove,
        remaining: *budget,
        best: vec![],
        floor: floor * (1. + 1e-12),
        volume6,
    };
    search.fill(&front, &BTreeSet::new(), &mut vec![], f64::INFINITY, 0.);
    *budget = search.remaining;
    if *budget == 0 || search.best.is_empty() {
        return false;
    }
    if limits.is_some_and(|guard| {
        !guard.accepts(
            inside.iter().map(|&i| scores[i].0),
            search.best.iter().map(|t| gamma(t.map(|v| points[v]))),
        )
    }) {
        return false;
    }
    for &i in inside.iter().rev() {
        tets.swap_remove(i);
    }
    tets.extend(search.best);
    true
}

fn smooth(points: &mut [Point], tets: &[Tet], v: usize, star: &[usize], limits: Limits) -> bool {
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
            star.iter().map(|&j| gamma(tets[j].map(|i| points[i]))),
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
/// Rebuild adjacency after each successful edit. Intended for small Tet4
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
    'edits: for count in 0..max_edits {
        let index = Index::new(points, tets)?;
        let boundary: BTreeSet<_> = index
            .incidence
            .iter()
            .filter(|(_, owners)| owners.len() == 1)
            .flat_map(|(f, _)| *f)
            .collect();
        let mut bad: Vec<_> = (0..tets.len())
            .filter(|&i| index.scores[i].0 < target)
            .collect();
        if bad.is_empty() {
            return Ok(count);
        }
        let limits = Limits::new(&index, target);
        bad.sort_by(|&a, &b| index.scores[a].0.total_cmp(&index.scores[b].0));
        let mut tried = BTreeSet::new();
        let mut edges = BTreeSet::new();
        for &i in &bad {
            let t = tets[i];
            for v in t {
                if !boundary.contains(&v)
                    && tried.insert(v)
                    && smooth(points, tets, v, &index.stars[v], limits)
                {
                    continue 'edits;
                }
            }
            for j in 1..4 {
                for &a in &t[..j] {
                    let b = t[j];
                    let edge = [a.min(b), a.max(b)];
                    if !edges.insert(edge) {
                        continue;
                    }
                    let star: BTreeSet<_> = index.stars[a]
                        .iter()
                        .copied()
                        .filter(|&i| tets[i].contains(&b))
                        .collect();
                    if !(3..=7).contains(&star.len())
                        || star.iter().any(|&i| {
                            faces(tets[i]).iter().any(|f| {
                                f.contains(&a)
                                    && f.contains(&b)
                                    && index.incidence[&key(*f).0].len() == 1
                            })
                        })
                    {
                        continue;
                    }
                    let mut remaining = budget;
                    if replace(
                        points,
                        tets,
                        &index.scores,
                        &star,
                        Some(edge),
                        &mut remaining,
                        Some(limits),
                    ) {
                        continue 'edits;
                    }
                }
            }
        }
        for i in bad {
            if grow(points, tets, &index, i, budget, Some(limits)) {
                continue 'edits;
            }
        }
        return Ok(count);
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
}
