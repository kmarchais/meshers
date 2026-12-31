//! Speculative Bowyer-Watson insertion. Workers read one immutable triangulation
//! and build replacement cavities, including their internal adjacency. Publish in
//! site order so strict in-sphere ties and peak budgets match the reference.
#[cfg(feature = "experimental-cavities")]
use super::validate;
use super::{Face, Mesh, Point, Shell, Tet, Triangulation, coord, faces, seed, validate_with};
use rayon::prelude::*;
use robust::{Coord3D, insphere, orient3d};
use std::collections::{HashMap, HashSet};

#[cfg(feature = "experimental-cavities")]
pub(super) mod resident;

type Site = Coord3D<f64>;
const INF: usize = usize::MAX;

// A hull face [a,b,c] has one extra tetrahedron [a,b,c,INF]. Its base
// [a,c,b] sees the finite cell. All four links are reciprocal, even at the hull.
struct Cell {
    nodes: Tet,
    neighbours: [usize; 4],
    born: usize,
}

impl Cell {
    fn new(nodes: Tet) -> Self {
        Self {
            nodes,
            neighbours: [INF; 4],
            born: INF,
        }
    }

    fn exterior(&self) -> bool {
        self.nodes[3] == INF
    }

    fn base(&self) -> usize {
        usize::from(self.exterior())
    }
}

#[derive(Default)]
struct PlanScratch {
    seen_gen: Vec<u32>,
    seen_inside: Vec<bool>,
    stamp: u32,
    front: Vec<(Face, Face, (usize, usize))>,
    open: HashMap<Face, (usize, usize), foldhash::fast::RandomState>,
}

impl PlanScratch {
    fn begin(&mut self, cell_count: usize) {
        self.stamp = self.stamp.wrapping_add(1);
        if self.stamp == 0 {
            self.seen_gen.fill(0);
            self.stamp = 1;
        }
        if self.seen_gen.len() < cell_count {
            self.seen_gen.resize(cell_count, 0);
            self.seen_inside.resize(cell_count, false);
        }
        self.front.clear();
    }
}

// Link equal faces. For a replacement patch, skip the one face per
// tetrahedron that will attach to the unmodified mesh.
fn stitch(cells: &mut [Cell], patch: bool) -> Result<(), String> {
    let mut open = HashMap::<Face, (usize, usize), foldhash::fast::RandomState>::default();
    stitch_with_scratch(cells, patch, &mut open)
}

fn stitch_with_scratch(
    cells: &mut [Cell],
    patch: bool,
    open: &mut HashMap<Face, (usize, usize), foldhash::fast::RandomState>,
) -> Result<(), String> {
    open.clear();
    for i in 0..cells.len() {
        for (j, mut key) in faces(cells[i].nodes).into_iter().enumerate() {
            if patch && j == cells[i].base() {
                continue;
            }
            key.sort_unstable();
            if let Some((other, side)) = open.remove(&key) {
                cells[i].neighbours[j] = other;
                cells[other].neighbours[side] = i;
            } else {
                open.insert(key, (i, j));
            }
        }
    }
    if !open.is_empty() {
        return Err("open Delaunay cavity".into());
    }
    Ok(())
}

struct Patch {
    removed: Vec<usize>,
    // Each new cell replaces the old link at (outside cell, side).
    boundary: Vec<(usize, usize)>,
    cells: Vec<Cell>,
}

struct Hull {
    cells: Vec<Cell>,
    free: Vec<usize>,
    next: usize,
    finite: usize,
    hint: usize,
    incident: Vec<usize>,
}

impl Hull {
    fn new(first: Tet, tracked: usize) -> Result<Self, String> {
        let mut cells = vec![Cell::new(first)];
        for [a, b, c] in faces(first) {
            cells.push(Cell::new([a, b, c, INF]));
        }
        stitch(&mut cells, false)?;
        for (i, c) in cells.iter_mut().enumerate() {
            c.born = i;
        }
        Ok(Self {
            cells,
            free: Vec::new(),
            next: 5,
            finite: 1,
            hint: 0,
            incident: vec![0; tracked],
        })
    }

    fn conflict(&self, id: usize, p: &[Site], x: Site) -> bool {
        let [a, b, c, d] = self.cells[id].nodes;
        if d != INF {
            return insphere(p[b], p[a], p[c], p[d], x) > 0.;
        }
        let side = orient3d(p[a], p[b], p[c], x);
        // If x lies in the plane, remove this hull triangle exactly when
        // its finite neighbour goes. Otherwise we would cone a zero-height tet.
        side < 0. || (side == 0. && self.conflict(self.cells[id].neighbours[0], p, x))
    }

    fn start_slot(&self, mut site: usize, hints: &[usize]) -> usize {
        // A nearby site can be waiting in the same speculative batch. Try its
        // own hint once, checking both slots against this snapshot. Caller
        // hints need not be acyclic or cover every site.
        for _ in 0..2 {
            let Some(&v) = hints.get(site) else { break };
            let Some(&slot) = self.incident.get(v) else {
                break;
            };
            let cell = &self.cells[slot];
            if cell.born != INF && !cell.exterior() && cell.nodes.contains(&v) {
                return slot;
            }
            site = v;
        }
        self.hint
    }

    fn walk(&self, p: &[Site], x: Site, mut id: usize) -> Option<usize> {
        // Bound the walk on degenerate inputs. A visible infinite cell or
        // any finite conflict is a valid seed for the connected cavity.
        for _ in 0..256 {
            let cell = &self.cells[id];
            if cell.exterior() || self.conflict(id, p, x) {
                return Some(id);
            }
            let Some(j) = faces(cell.nodes)
                .into_iter()
                .position(|[a, b, c]| orient3d(p[a], p[b], p[c], x) < 0.)
            else {
                break;
            };
            id = cell.neighbours[j];
        }
        None
    }

    #[cfg_attr(not(any(test, feature = "experimental-cavities")), allow(dead_code))]
    fn plan(&self, p: &[Site], i: usize, hints: &[usize]) -> Result<Patch, String> {
        let mut scratch = PlanScratch::default();
        self.plan_with_scratch(p, i, hints, &mut scratch)
    }

    fn plan_with_scratch(
        &self,
        p: &[Site],
        i: usize,
        hints: &[usize],
        scratch: &mut PlanScratch,
    ) -> Result<Patch, String> {
        self.plan_at(p, i, self.start_slot(i, hints), scratch)
    }

    fn plan_at(
        &self,
        p: &[Site],
        i: usize,
        start: usize,
        scratch: &mut PlanScratch,
    ) -> Result<Patch, String> {
        let x = p[i];
        let first = self
            .walk(p, x, start)
            .or_else(|| {
                (0..self.cells.len())
                    .find(|&id| self.cells[id].born != INF && self.conflict(id, p, x))
            })
            .ok_or("empty insertion cavity")?;
        scratch.begin(self.cells.len());
        let stamp = scratch.stamp;
        let mut removed = vec![first];
        scratch.seen_gen[first] = stamp;
        scratch.seen_inside[first] = true;
        let mut cursor = 0;
        while cursor < removed.len() {
            let id = removed[cursor];
            let cell = &self.cells[id];
            cursor += 1;
            for (j, &other) in cell.neighbours.iter().enumerate() {
                let inside = if scratch.seen_gen[other] == stamp {
                    scratch.seen_inside[other]
                } else {
                    let hit = self.conflict(other, p, x);
                    scratch.seen_gen[other] = stamp;
                    scratch.seen_inside[other] = hit;
                    if hit {
                        removed.push(other);
                    }
                    hit
                };
                if !inside {
                    let side = self.cells[other]
                        .neighbours
                        .iter()
                        .position(|&n| n == id)
                        .ok_or("broken Delaunay adjacency")?;
                    // The infinite cell knows the orientation but may start
                    // at a different vertex. Retain the finite face's cycle.
                    let face = if cell.exterior() && j == 0 {
                        let [a, b, c] = faces(self.cells[other].nodes)[side];
                        [a, c, b]
                    } else {
                        faces(cell.nodes)[j]
                    };
                    let mut key = face;
                    key.sort_unstable();
                    scratch.front.push((key, face, (other, side)));
                }
            }
        }
        Self::replacement_with_scratch(p, i, removed, &mut scratch.front, &mut scratch.open)
    }

    #[cfg(feature = "experimental-cavities")]
    fn replacement(
        p: &[Site],
        i: usize,
        removed: Vec<usize>,
        mut front: Vec<(Face, Face, (usize, usize))>,
    ) -> Result<Patch, String> {
        let mut open = HashMap::<Face, (usize, usize), foldhash::fast::RandomState>::default();
        Self::replacement_with_scratch(p, i, removed, &mut front, &mut open)
    }

    fn replacement_with_scratch(
        p: &[Site],
        i: usize,
        removed: Vec<usize>,
        front: &mut [(Face, Face, (usize, usize))],
        open: &mut HashMap<Face, (usize, usize), foldhash::fast::RandomState>,
    ) -> Result<Patch, String> {
        let x = p[i];
        // Match the reference's lexicographic boundary face order.
        front.sort_unstable_by_key(|f| f.0);
        let mut cells = Vec::with_capacity(front.len());
        let mut boundary = Vec::with_capacity(front.len());
        for &(_, mut face, link) in front.iter() {
            if face[1] == INF {
                face.rotate_right(1);
            }
            let [a, b, c] = face;
            let nodes = if c == INF {
                [a, b, i, INF]
            } else {
                if orient3d(p[a], p[c], p[b], x) >= 0. {
                    return Err("invalid insertion cavity orientation".into());
                }
                [a, c, b, i]
            };
            cells.push(Cell::new(nodes));
            boundary.push(link);
        }
        if cells.iter().all(Cell::exterior) {
            return Err("empty finite insertion cavity".into());
        }
        stitch_with_scratch(&mut cells, true, open)?;
        Ok(Patch {
            removed,
            boundary,
            cells,
        })
    }

    fn stale(&self, patch: &Patch, snapshot: usize) -> bool {
        // Recycled slots carry a new birth sequence. Even a changed neighbour
        // outside the old cavity could now conflict with the proposed point.
        patch
            .removed
            .iter()
            .chain(patch.boundary.iter().map(|(id, _)| id))
            .any(|&id| self.cells[id].born >= snapshot)
    }

    fn commit(&mut self, patch: Patch, budget: usize) -> Result<(), String> {
        self.commit_tracking(patch, budget, |_| {})
    }

    fn commit_tracking(
        &mut self,
        patch: Patch,
        budget: usize,
        changed: impl FnMut(usize),
    ) -> Result<(), String> {
        self.commit_with_deltas(patch, budget, changed, |_, _| {})
    }

    fn commit_with_deltas(
        &mut self,
        patch: Patch,
        budget: usize,
        mut changed: impl FnMut(usize),
        mut on_delta: impl FnMut(bool, Tet),
    ) -> Result<(), String> {
        // Most insertions fit even before reclaiming the cavity. Near the
        // limit, count only finite cells and reject before changing any links.
        if self.finite + patch.cells.len() > budget {
            let removed = patch
                .removed
                .iter()
                .filter(|&&id| !self.cells[id].exterior())
                .count();
            let added = patch.cells.iter().filter(|cell| !cell.exterior()).count();
            if self.finite - removed + added > budget {
                return Err("Delaunay cell budget exceeded".into());
            }
        }
        for id in patch.removed {
            if !self.cells[id].exterior() {
                on_delta(false, self.cells[id].nodes);
                self.finite -= 1;
            }
            self.cells[id].born = INF;
            self.free.push(id);
        }
        let mut ids = Vec::with_capacity(patch.cells.len());
        for _ in &patch.cells {
            ids.push(self.free.pop().unwrap_or_else(|| {
                self.cells.push(Cell::new([INF; 4]));
                self.cells.len() - 1
            }));
        }
        for ((mut cell, (outside, side)), &slot) in
            patch.cells.into_iter().zip(patch.boundary).zip(&ids)
        {
            let base = cell.base();
            for (j, n) in cell.neighbours.iter_mut().enumerate() {
                *n = if j == base { outside } else { ids[*n] };
            }
            self.cells[outside].neighbours[side] = slot;
            changed(slot);
            changed(outside);
            if !cell.exterior() {
                on_delta(true, cell.nodes);
                self.finite += 1;
                self.hint = slot;
                if !self.incident.is_empty() {
                    for v in cell.nodes {
                        self.incident[v] = slot;
                    }
                }
            }
            cell.born = self.next;
            self.next += 1;
            self.cells[slot] = cell;
        }
        Ok(())
    }

    fn finish(self, points: &[Point]) -> Triangulation {
        let mut hull = Shell::new();
        let mut ordered = Vec::with_capacity(self.finite);
        for cell in self.cells.iter().filter(|c| c.born != INF && !c.exterior()) {
            for (f, n) in faces(cell.nodes).into_iter().zip(cell.neighbours) {
                if self.cells[n].exterior() {
                    super::toggle(&mut hull, f);
                }
            }
            ordered.push((cell.born, cell.nodes));
        }
        ordered.sort_unstable_by_key(|item| item.0);
        let tets = ordered.into_iter().map(|(_, t)| t).collect();
        Triangulation {
            points: points.to_vec(),
            cells: tets,
            hull,
        }
    }

    fn into_cells(self) -> Vec<Tet> {
        let mut ordered = Vec::with_capacity(self.finite);
        for cell in self.cells.iter().filter(|c| c.born != INF && !c.exterior()) {
            ordered.push((cell.born, cell.nodes));
        }
        ordered.sort_unstable_by_key(|item| item.0);
        ordered.into_iter().map(|(_, t)| t).collect()
    }
}

/// Reusable local-cavity Delaunay hull that supports incremental Steiner
/// insertions with exact cavity deltas and vertex-hinted point location.
/// Input indices, insertion order, cospherical ties, and peak finite-cell
/// budgets match [`super::generate`].
pub struct IncrementalHull {
    points: Vec<Point>,
    coords: Vec<Site>,
    seen_points: HashSet<[u64; 3], foldhash::fast::RandomState>,
    hull: Hull,
    scratch: PlanScratch,
}

impl IncrementalHull {
    /// Build an incremental local-cavity hull from an initial point set.
    ///
    /// # Errors
    /// Rejects duplicate, nonfinite, degenerate or extreme-scale input, and
    /// budgets below the peak number of live finite tetrahedra.
    pub fn new(
        points: &[Point],
        threads: usize,
        max_tets: usize,
        hints: &[usize],
    ) -> Result<Self, String> {
        Self::build(points, threads, max_tets, hints, true)
    }

    fn build(
        points: &[Point],
        threads: usize,
        max_tets: usize,
        hints: &[usize],
        track_incident: bool,
    ) -> Result<Self, String> {
        let mut seen_points =
            HashSet::with_capacity_and_hasher(points.len(), foldhash::fast::RandomState::default());
        validate_with(points, threads, max_tets, 0, |key| seen_points.insert(key))?;
        let coords: Vec<_> = points.iter().copied().map(coord).collect();
        let first = seed(&coords)?;
        let tracked = if track_incident || !hints.is_empty() {
            coords.len()
        } else {
            0
        };
        let mut hull = Hull::new(first, tracked)?;
        let sites: Vec<_> = (0..coords.len()).filter(|i| !first.contains(i)).collect();
        let pool = if threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .map_err(|e| e.to_string())?,
            )
        } else {
            None
        };
        let mut scratch = PlanScratch::default();
        for batch in sites.chunks(threads * 4) {
            if let Some(pool) = &pool {
                let snapshot = hull.next;
                let plans: Vec<_> = pool.install(|| {
                    batch
                        .par_iter()
                        .map_init(PlanScratch::default, |local, &i| {
                            hull.plan_with_scratch(&coords, i, hints, local)
                        })
                        .collect()
                });
                for (&i, proposal) in batch.iter().zip(plans) {
                    // A speculative failure may disappear after earlier insertions.
                    let patch = match proposal {
                        Ok(patch) if !hull.stale(&patch, snapshot) => patch,
                        _ => hull.plan_with_scratch(&coords, i, hints, &mut scratch)?,
                    };
                    hull.commit(patch, max_tets)?;
                }
            } else {
                for &i in batch {
                    let patch = hull.plan_with_scratch(&coords, i, hints, &mut scratch)?;
                    hull.commit(patch, max_tets)?;
                }
            }
        }
        Ok(Self {
            points: points.to_vec(),
            coords,
            seen_points,
            hull,
            scratch,
        })
    }

    /// Visit every live finite tetrahedron without allocating or sorting.
    pub fn for_each_tet(&self, mut f: impl FnMut(Tet)) {
        for cell in &self.hull.cells {
            if cell.born != INF && !cell.exterior() {
                f(cell.nodes);
            }
        }
    }

    /// Insert one Steiner point using an optional nearby vertex index to seed
    /// the local walk, invoking `on_delta(added, tet)` for each removed
    /// (`added == false`) and newly created (`added == true`) finite
    /// tetrahedron. Leaves the hull unchanged on error.
    ///
    /// # Errors
    /// Rejects nonfinite, extreme-scale or duplicate coordinates, degenerate
    /// cavities, or budgets below the peak number of live finite tetrahedra.
    pub fn insert_point_delta(
        &mut self,
        point: Point,
        hint: Option<usize>,
        max_tets: usize,
        on_delta: impl FnMut(bool, Tet),
    ) -> Result<usize, String> {
        if point
            .iter()
            .any(|&v| !v.is_finite() || v.abs() > 1e30 || (v != 0. && v.abs() < 1e-30))
        {
            return Err("nonfinite or extreme coordinates".into());
        }
        let key = point.map(|v| if v == 0. { 0 } else { v.to_bits() });
        if self.seen_points.contains(&key) {
            return Err("duplicate vertex".into());
        }
        let id = self.points.len();
        let start = hint
            .and_then(|v| {
                let &slot = self.hull.incident.get(v)?;
                let cell = &self.hull.cells[slot];
                (cell.born != INF && !cell.exterior() && cell.nodes.contains(&v)).then_some(slot)
            })
            .unwrap_or(self.hull.hint);
        self.coords.push(coord(point));
        self.hull.incident.push(self.hull.hint);
        let patch = match self
            .hull
            .plan_at(&self.coords, id, start, &mut self.scratch)
        {
            Ok(patch) => patch,
            Err(err) => {
                self.coords.pop();
                self.hull.incident.pop();
                return Err(err);
            }
        };
        if let Err(err) = self
            .hull
            .commit_with_deltas(patch, max_tets, |_| {}, on_delta)
        {
            self.coords.pop();
            self.hull.incident.pop();
            return Err(err);
        }
        self.points.push(point);
        self.seen_points.insert(key);
        Ok(id)
    }

    /// Consume the hull and return all live finite tetrahedra in birth order.
    pub fn into_cells(self) -> Vec<Tet> {
        self.hull.into_cells()
    }

    /// Consume the hull and build a [`Triangulation`].
    pub fn into_triangulation(self) -> Triangulation {
        self.hull.finish(&self.points)
    }
}

/// Fill a point cloud's convex hull using parallel cavity construction.
/// The single-worker path uses the same local algorithm without speculation.
/// Input indices, insertion order and cospherical ties follow [super::generate].
///
/// # Errors
/// Invalid input, inconsistent cavities or a peak finite-cell count over the budget.
pub fn generate_parallel(
    points: &[Point],
    threads: usize,
    max_tets: usize,
) -> Result<Mesh, String> {
    Ok(
        Triangulation::parallel_for_carving(points, threads, max_tets)?
            .checked()?
            .into_mesh(),
    )
}

impl Triangulation {
    /// Build the initial convex hull for tagged boundary recovery. Later Steiner
    /// batches can use [Self::insert_for_carving] without renumbering vertices.
    /// The caller must check retained cells on final coordinates after carving.
    ///
    /// # Errors
    /// As for [generate_parallel], except the ordinary determinant check is deferred.
    pub fn parallel_for_carving(
        points: &[Point],
        threads: usize,
        max_tets: usize,
    ) -> Result<Self, String> {
        Self::parallel_with_hints(points, threads, max_tets, &[])
    }

    /// Like [Self::parallel_for_carving], with an optional starting vertex
    /// per site for point location. Indices refer to the input point order.
    /// If the suggested site is pending, try its hint once. Missing or
    /// invalid hints fall back to the last finite insertion.
    /// Check retained cells on final coordinates after carving.
    ///
    /// # Errors
    /// As for [Self::parallel_for_carving].
    pub fn parallel_with_hints(
        points: &[Point],
        threads: usize,
        max_tets: usize,
        hints: &[usize],
    ) -> Result<Self, String> {
        IncrementalHull::build(points, threads, max_tets, hints, false)
            .map(IncrementalHull::into_triangulation)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pending_neighbour_still_gives_a_local_walk() {
        // The last insertion is more than 256 unit slabs from the query.
        let mut p = Vec::new();
        for x in 0..=260 {
            for [y, z] in [[0., 0.], [1., 0.], [0., 1.], [1., 1.]] {
                p.push(coord([f64::from(x), y, z]));
            }
        }
        let pending = p.len();
        let site = pending + 1;
        p.extend([coord([0.2, 0.2, 0.2]), coord([0.3, 0.2, 0.2])]);
        let first = seed(&p).unwrap();
        let mut hull = Hull::new(first, p.len()).unwrap();
        for i in (0..pending).filter(|v| !first.contains(v)) {
            let patch = hull.plan(&p, i, &[]).unwrap();
            hull.commit(patch, 4096).unwrap();
        }

        let mut hints = vec![INF; p.len()];
        hints[site] = pending;
        hints[pending] = 0;
        assert!(hull.walk(&p, p[site], hull.hint).is_none());
        let start = hull.start_slot(site, &hints);
        assert_eq!(start, hull.incident[0]);
        let hit = hull.walk(&p, p[site], start).unwrap();
        assert!(hull.conflict(hit, &p, p[site]));

        // With a cycle neither slot contains its requested vertex. The
        // exhaustive search must still produce the same replacement.
        let local = hull.plan(&p, site, &hints).unwrap();
        hints[pending] = site;
        assert_eq!(hull.start_slot(site, &hints), hull.hint);
        let scanned = hull.plan(&p, site, &hints).unwrap();
        assert_eq!(local.boundary, scanned.boundary);
        assert!(
            local
                .cells
                .iter()
                .map(|c| c.nodes)
                .eq(scanned.cells.iter().map(|c| c.nodes))
        );
    }

    #[test]
    fn over_budget_patch_leaves_the_hull_untouched() {
        let points = [[0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0.25; 3]];
        let p = points.map(coord);
        let mut hull = Hull::new(seed(&p).unwrap(), p.len()).unwrap();
        let patch = hull.plan(&p, 4, &[]).unwrap();
        assert_eq!(
            hull.commit(patch, 1).unwrap_err(),
            "Delaunay cell budget exceeded"
        );
        assert_eq!(hull.finite, 1);
        assert_eq!(hull.cells.len(), 5);
        assert_eq!(hull.next, 5);
        assert!(hull.free.is_empty());
        let retry = hull.plan(&p, 4, &[]).unwrap();
        hull.commit(retry, 4).unwrap();
        assert_eq!(hull.finite, 4);
    }

    #[test]
    fn incremental_hull_deltas_and_rollback_match_generate() {
        let initial = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [1., 1., 1.],
        ];
        let extra = [[0.25, 0.25, 0.25], [0.5, 0.5, 0.0], [0.75, 0.25, 0.5]];
        let mut hull = IncrementalHull::new(&initial, 1, 256, &[]).unwrap();
        let mut live = std::collections::BTreeSet::new();
        hull.for_each_tet(|t| {
            assert!(live.insert(t));
        });
        // Duplicate and over-budget insertions must fail atomically without firing deltas.
        let mut fired = false;
        assert!(
            hull.insert_point_delta(initial[0], Some(0), 256, |_, _| fired = true)
                .is_err()
        );
        assert!(
            hull.insert_point_delta(extra[0], Some(0), 1, |_, _| fired = true)
                .is_err()
        );
        assert!(!fired);

        for (k, &pt) in extra.iter().enumerate() {
            let id = hull
                .insert_point_delta(pt, Some(k), 256, |added, tet| {
                    if added {
                        assert!(live.insert(tet));
                    } else {
                        assert!(live.remove(&tet));
                    }
                })
                .unwrap();
            assert_eq!(id, initial.len() + k);
        }
        let mut all_points = initial.to_vec();
        all_points.extend_from_slice(&extra);
        let expected = super::super::generate(&all_points, 1, 256).unwrap();
        let cells = hull.into_cells();
        assert_eq!(cells, expected.tets);
        assert_eq!(
            cells
                .iter()
                .copied()
                .collect::<std::collections::BTreeSet<_>>(),
            live
        );
    }
}
