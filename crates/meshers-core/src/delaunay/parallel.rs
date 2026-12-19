//! Speculative Bowyer-Watson insertion. Workers read one immutable triangulation
//! and build replacement cavities, including their internal adjacency. Publish in
//! site order so strict in-sphere ties and peak budgets match the reference.
use super::{Face, Mesh, Point, Shell, Tet, Triangulation, coord, faces, seed, validate};
use rayon::prelude::*;
use robust::{Coord3D, insphere, orient3d};
use std::collections::HashMap;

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

// Link equal faces. For a replacement patch, skip the one face per
// tetrahedron that will attach to the unmodified mesh.
fn stitch(cells: &mut [Cell], patch: bool) -> Result<(), String> {
    let mut open = HashMap::<Face, (usize, usize), foldhash::fast::RandomState>::default();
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

    fn plan(&self, p: &[Site], i: usize, hints: &[usize]) -> Result<Patch, String> {
        let x = p[i];
        let first = self
            .walk(p, x, self.start_slot(i, hints))
            .or_else(|| {
                (0..self.cells.len())
                    .find(|&id| self.cells[id].born != INF && self.conflict(id, p, x))
            })
            .ok_or("empty insertion cavity")?;
        let mut removed = vec![first];
        let mut seen = HashMap::<usize, bool, foldhash::fast::RandomState>::default();
        seen.insert(first, true);
        let mut front = Vec::new();
        let mut cursor = 0;
        while cursor < removed.len() {
            let id = removed[cursor];
            let cell = &self.cells[id];
            cursor += 1;
            for (j, &other) in cell.neighbours.iter().enumerate() {
                let inside = seen.entry(other).or_insert_with(|| {
                    let hit = self.conflict(other, p, x);
                    if hit {
                        removed.push(other);
                    }
                    hit
                });
                if !*inside {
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
                    front.push((key, face, (other, side)));
                }
            }
        }
        Self::replacement(p, i, removed, front)
    }

    fn replacement(
        p: &[Site],
        i: usize,
        removed: Vec<usize>,
        mut front: Vec<(Face, Face, (usize, usize))>,
    ) -> Result<Patch, String> {
        let x = p[i];
        // Match the reference's lexicographic boundary face order.
        front.sort_unstable_by_key(|f| f.0);
        let mut cells = Vec::with_capacity(front.len());
        let mut boundary = Vec::with_capacity(front.len());
        for (_, mut face, link) in front {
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
        stitch(&mut cells, true)?;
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
        mut changed: impl FnMut(usize),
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
            self.finite -= usize::from(!self.cells[id].exterior());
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
        validate(points, threads, max_tets, 0)?;
        let p: Vec<_> = points.iter().copied().map(coord).collect();
        let first = seed(&p)?;
        let mut hull = Hull::new(first, if hints.is_empty() { 0 } else { p.len() })?;
        let sites: Vec<_> = (0..p.len()).filter(|i| !first.contains(i)).collect();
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
        for batch in sites.chunks(threads * 4) {
            if let Some(pool) = &pool {
                let snapshot = hull.next;
                let plans: Vec<_> =
                    pool.install(|| batch.par_iter().map(|&i| hull.plan(&p, i, hints)).collect());
                for (&i, proposal) in batch.iter().zip(plans) {
                    // A speculative failure may disappear after earlier insertions.
                    let patch = match proposal {
                        Ok(patch) if !hull.stale(&patch, snapshot) => patch,
                        _ => hull.plan(&p, i, hints)?,
                    };
                    hull.commit(patch, max_tets)?;
                }
            } else {
                for &i in batch {
                    let patch = hull.plan(&p, i, hints)?;
                    hull.commit(patch, max_tets)?;
                }
            }
        }
        Ok(hull.finish(points))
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
}
