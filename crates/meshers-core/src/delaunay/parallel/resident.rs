//! Experimental trusted accelerator interface. Geometric decisions outside
//! the device filter (including the infinite hull) always use CPU predicates.
use super::{Cell, Hull, INF, Patch, Shell, Site, Triangulation, coord, faces, seed, validate};
use crate::Point;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::HashSet;
use std::time::Instant;

const LIMIT: usize = 1 << 28;
const BOOTSTRAP: usize = 2048;

fn validate_resident(points: &[Point], threads: usize, budget: usize) -> Result<(), String> {
    if points.len() >= LIMIT {
        return Err("invalid accelerator dimensions".into());
    }
    // Only membership matters. No hash iteration order enters the insertion order.
    let mut unique = HashSet::with_capacity(points.len());
    super::super::validate_with(points, threads, budget, 0, |key| unique.insert(key))
}

/// Device-side counters returned by one full GPU-resident wave run.
#[derive(Default, Clone, Copy, Debug)]
pub struct ResidentRun {
    pub num_cells: usize,
    pub deferred: usize,
    pub waves: usize,
    pub committed: usize,
    pub conflicts: usize,
    pub dead: usize,
}

/// Per-stage breakdown returned by [`Triangulation::accelerated_resident`].
#[derive(Default, Serialize)]
pub struct ResidentReport {
    pub waves: usize,
    pub gpu_committed: usize,
    pub gpu_conflicts: usize,
    pub gpu_dead: usize,
    pub cpu_fallback: usize,
    pub validation_seconds: f64,
    pub bootstrap_seconds: f64,
    pub device_seconds: f64,
    pub reconstruct_seconds: f64,
    pub fallback_seconds: f64,
    pub finish_seconds: f64,
}

/// A trusted device engine that performs cavity discovery, conflict resolution,
/// replacement construction, internal stitching, and adjacency commits in waves.
///
/// Each cell is encoded as `[v0, v1, v2, v3, n0, n1, n2, n3]` with `u32::MAX`
/// denoting the infinite vertex (in `v[3]`) or a dead slot (in `v[0]`).
pub trait ResidentEngine {
    /// Override the number of ordered CPU insertions after the four seed vertices.
    fn bootstrap_sites(&self) -> Option<usize> {
        None
    }

    /// Run wave-parallel insertions on the device starting from `init_cells`.
    /// Writes the resulting cell table into `out_cells[..run.num_cells]` and
    /// any sites requiring exact CPU predicates into `out_deferred[..run.deferred]`.
    ///
    /// # Errors
    /// Device failures abort the fill.
    fn run_waves(
        &mut self,
        init_cells: &[[u32; 8]],
        rest_sites: &[u32],
        out_cells: &mut [[u32; 8]],
        out_deferred: &mut [u32],
    ) -> Result<ResidentRun, String>;
}

/// A trusted numerical adapter for finite Delaunay cavities. One engine per hull.
/// Each update is a slot, four vertices and four neighbours in Meshers face order.
/// The infinite vertex is u32::MAX. Requests are (site, starting slot).
/// Output rows contain a count then up to 64 packed records (low 28 bits slot,
/// high four bits exposed-face mask). A zero count requests exact CPU fallback.
pub trait CavityEngine {
    /// Apply the snapshot delta before evaluating any requests.
    ///
    /// # Errors
    /// Device failures abort the whole fill.
    fn search(
        &mut self,
        updates: &[[u32; 9]],
        requests: &[[u32; 2]],
        results: &mut [[u32; 65]],
    ) -> Result<(), String>;
}

#[derive(Default, Serialize)]
pub struct CavityStats {
    pub batches: usize,
    pub updates: usize,
    pub committed: usize,
    pub stale: usize,
    pub retries: usize,
}

fn index(i: usize) -> u32 {
    u32::try_from(i).expect("bounded slot or site")
}
fn encode(id: usize, c: &Cell) -> [u32; 9] {
    let mut row = [0; 9];
    row[0] = index(id);
    row[1..5].copy_from_slice(&c.nodes.map(|v| if v == INF { u32::MAX } else { index(v) }));
    row[5..].copy_from_slice(&c.neighbours.map(index));
    row
}

impl Hull {
    // Reconstruction assigns birth numbers in slot order. CPU repairs can
    // reuse any slot, but their birth numbers all follow the downloaded ones.
    fn finish_resident(
        &self,
        points: &[Point],
        first_repair: usize,
    ) -> Result<Triangulation, String> {
        let mut hull = Shell::new();
        let mut cells = Vec::with_capacity(self.finite);
        let mut repaired = Vec::new();
        for (slot, cell) in self.cells.iter().enumerate() {
            if cell.born == INF {
                continue;
            }
            if cell.exterior() {
                // Visit one link per boundary triangle instead of four per
                // finite cell. Keep the finite face's original vertex cycle.
                let inner = &self.cells[cell.neighbours[0]];
                if inner.born == INF || inner.exterior() {
                    return Err("invalid finite neighbour of hull face".into());
                }
                let side = inner
                    .neighbours
                    .iter()
                    .position(|&n| n == slot)
                    .ok_or("broken hull face link")?;
                super::super::toggle(&mut hull, faces(inner.nodes)[side]);
            } else if cell.born < first_repair {
                cells.push(cell.nodes);
            } else {
                repaired.push((cell.born, cell.nodes));
            }
        }
        repaired.sort_unstable_by_key(|item| item.0);
        cells.extend(repaired.into_iter().map(|(_, t)| t));
        Ok(Triangulation {
            points: points.to_vec(),
            cells,
            hull,
        })
    }

    fn decode(&self, p: &[Site], i: usize, row: &[u32; 65]) -> Result<Patch, String> {
        let mut removed = Vec::new();
        let mut front = Vec::new();
        for &packed in &row[1..=row[0] as usize] {
            let id = packed as usize & (LIMIT - 1);
            let c = self.cells.get(id).ok_or("invalid device slot")?;
            if c.exterior() || c.born == INF {
                return Err("invalid device cavity".into());
            }
            removed.push(id);
            for (j, face) in faces(c.nodes).into_iter().enumerate() {
                if packed & (1 << (28 + j)) == 0 {
                    continue;
                }
                let other = c.neighbours[j];
                let side = self.cells[other]
                    .neighbours
                    .iter()
                    .position(|&n| n == id)
                    .ok_or("broken cavity link")?;
                let mut key = face;
                key.sort_unstable();
                front.push((key, face, (other, side)));
            }
        }
        Self::replacement(p, i, removed, front)
    }
}

impl Triangulation {
    /// Build a hull using a device mirror and ordered commits. As with
    /// `parallel_for_carving`, check retained cells on physical coordinates.
    ///
    /// # Errors
    /// Invalid inputs, cell or device capacity limits and accelerator failures.
    pub fn accelerated(
        points: &[Point],
        threads: usize,
        budget: usize,
        hints: &[usize],
        width: usize,
        engine: &mut impl CavityEngine,
    ) -> Result<(Self, CavityStats), String> {
        validate(points, threads, budget, 0)?;
        if points.len() >= LIMIT || !(1..=65536).contains(&width) {
            return Err("invalid accelerator dimensions".into());
        }
        let p: Vec<_> = points.iter().copied().map(coord).collect();
        let first = seed(&p)?;
        let mut hull = Hull::new(first, p.len())?;
        let sites: Vec<_> = (0..p.len()).filter(|v| !first.contains(v)).collect();
        let (initial, rest) = sites.split_at(BOOTSTRAP.min(sites.len()));
        for &i in initial {
            let patch = hull.plan(&p, i, hints)?;
            hull.commit(patch, budget)?;
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| e.to_string())?;
        let mut dirty: Vec<_> = (0..hull.cells.len()).collect();
        let mut rows = vec![[0; 65]; width];
        let mut stats = CavityStats::default();
        for batch in rest.chunks(width) {
            if hull.cells.len() >= LIMIT {
                return Err("device index limit".into());
            }
            let snapshot = hull.next;
            dirty.sort_unstable();
            dirty.dedup();
            // Vacated slots have no incoming live links. Refresh on reuse.
            let updates: Vec<_> = dirty
                .drain(..)
                .filter(|&id| hull.cells[id].born != INF)
                .map(|id| encode(id, &hull.cells[id]))
                .collect();
            let requests: Vec<_> = batch
                .iter()
                .map(|&i| [index(i), index(hull.start_slot(i, hints))])
                .collect();
            let results = &mut rows[..batch.len()];
            results.fill([0; 65]);
            engine.search(&updates, &requests, results)?;
            stats.batches += 1;
            stats.updates += updates.len();
            let plans: Vec<_> = pool.install(|| {
                batch
                    .par_iter()
                    .zip(&*results)
                    .map(|(&i, row)| {
                        if (1..=64).contains(&row[0])
                            && let Ok(patch) = hull.decode(&p, i, row)
                        {
                            return (true, Ok(patch));
                        }
                        (false, hull.plan(&p, i, hints))
                    })
                    .collect()
            });
            for (&i, (device, proposal)) in batch.iter().zip(plans) {
                let patch = match proposal {
                    Ok(patch) if !hull.stale(&patch, snapshot) => {
                        stats.committed += usize::from(device);
                        patch
                    }
                    _ => {
                        stats.stale += 1;
                        hull.plan(&p, i, hints)?
                    }
                };
                stats.retries += usize::from(!device);
                hull.commit_tracking(patch, budget, |slot| dirty.push(slot))?;
            }
        }
        Ok((hull.finish(points), stats))
    }

    /// Build a hull using a GPU-resident engine that constructs replacement
    /// tetrahedra, stitches adjacency, and commits conflict-free waves on the
    /// device, deferring degenerate or overflowed cavities to exact CPU predicates.
    ///
    /// Unlike [`Self::accelerated`], conflict-free waves commit in wave order, so
    /// cospherical polyhedra may triangulate differently from strict input order
    /// while remaining a globally valid Delaunay triangulation.
    ///
    /// # Errors
    /// Invalid inputs, capacity limits, corrupt device topology, or engine errors.
    pub fn accelerated_resident(
        points: &[Point],
        threads: usize,
        budget: usize,
        hints: &[usize],
        engine: &mut impl ResidentEngine,
    ) -> Result<(Self, ResidentReport), String> {
        let start = Instant::now();
        validate_resident(points, threads, budget)?;
        let t0 = Instant::now();
        let p: Vec<_> = points.iter().copied().map(coord).collect();
        let first = seed(&p)?;
        let mut hull = Hull::new(first, p.len())?;
        let sites: Vec<_> = (0..p.len()).filter(|v| !first.contains(v)).collect();
        let bootstrap = engine.bootstrap_sites().unwrap_or(BOOTSTRAP);
        let (initial, rest) = sites.split_at(bootstrap.min(sites.len()));
        for &i in initial {
            let patch = hull.plan(&p, i, hints)?;
            hull.commit(patch, budget)?;
        }
        let init_cells: Vec<[u32; 8]> = hull
            .cells
            .iter()
            .map(|c| {
                if c.born == INF {
                    [u32::MAX; 8]
                } else {
                    let mut row = [0u32; 8];
                    row[0..4].copy_from_slice(
                        &c.nodes.map(|v| if v == INF { u32::MAX } else { index(v) }),
                    );
                    row[4..8].copy_from_slice(&c.neighbours.map(index));
                    row
                }
            })
            .collect();
        let rest_sites: Vec<u32> = rest.iter().map(|&i| index(i)).collect();
        let capacity = budget.min(LIMIT - 1);
        let mut out_cells = vec![[0u32; 8]; capacity];
        let mut out_deferred = vec![0u32; rest_sites.len()];
        let t1 = Instant::now();

        let run = engine.run_waves(&init_cells, &rest_sites, &mut out_cells, &mut out_deferred)?;
        let t2 = Instant::now();

        if run.num_cells == 0
            || run.num_cells > capacity
            || run.deferred > rest_sites.len()
            || run.committed != rest_sites.len() - run.deferred
        {
            return Err("invalid resident engine output dimensions".into());
        }

        // Reconstruct Hull from the returned GPU cell table.
        let mut cells = Vec::with_capacity(run.num_cells);
        let mut free = Vec::new();
        let mut incident = vec![0usize; p.len()];
        let mut finite = 0usize;
        let mut hint = 0usize;
        let mut next = 0usize;
        for (slot, row) in out_cells[..run.num_cells].iter().enumerate() {
            if row[0] == u32::MAX {
                cells.push(Cell::new([INF; 4]));
                free.push(slot);
                continue;
            }
            let nodes = [
                row[0] as usize,
                row[1] as usize,
                row[2] as usize,
                if row[3] == u32::MAX {
                    INF
                } else {
                    row[3] as usize
                },
            ];
            if nodes[0] >= p.len()
                || nodes[1] >= p.len()
                || nodes[2] >= p.len()
                || (nodes[3] != INF && nodes[3] >= p.len())
            {
                return Err("out-of-range device vertex index".into());
            }
            let neighbours = [
                row[4] as usize,
                row[5] as usize,
                row[6] as usize,
                row[7] as usize,
            ];
            if neighbours.iter().any(|&n| n >= run.num_cells) {
                return Err("out-of-range device neighbour index".into());
            }
            if nodes[3] != INF {
                finite += 1;
                hint = slot;
                for v in nodes {
                    incident[v] = slot;
                }
            }
            cells.push(Cell {
                nodes,
                neighbours,
                born: next,
            });
            next += 1;
        }
        if finite > budget {
            return Err("Delaunay cell budget exceeded".into());
        }
        drop(out_cells);
        hull = Hull {
            cells,
            free,
            next,
            finite,
            hint,
            incident,
        };
        let t3 = Instant::now();

        // Finish any deferred sites on CPU with exact adaptive predicates.
        let deferred = &out_deferred[..run.deferred];
        if deferred.iter().any(|&i| i as usize >= p.len()) {
            return Err("out-of-range deferred site".into());
        }
        if !deferred.is_empty() {
            if threads > 1 && deferred.len() > 32 {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .map_err(|e| e.to_string())?;
                for batch in deferred.chunks(threads * 4) {
                    let snapshot = hull.next;
                    let plans: Vec<_> = pool.install(|| {
                        batch
                            .par_iter()
                            .map(|&i| hull.plan(&p, i as usize, hints))
                            .collect()
                    });
                    for (&i, proposal) in batch.iter().zip(plans) {
                        let patch = match proposal {
                            Ok(patch) if !hull.stale(&patch, snapshot) => patch,
                            _ => hull.plan(&p, i as usize, hints)?,
                        };
                        hull.commit(patch, budget)?;
                    }
                }
            } else {
                for &i in deferred {
                    let patch = hull.plan(&p, i as usize, hints)?;
                    hull.commit(patch, budget)?;
                }
            }
        }
        let t4 = Instant::now();
        let result = hull.finish_resident(points, next)?;
        drop(hull);
        let t5 = Instant::now();

        let report = ResidentReport {
            waves: run.waves,
            gpu_committed: run.committed,
            gpu_conflicts: run.conflicts,
            gpu_dead: run.dead,
            cpu_fallback: run.deferred,
            validation_seconds: (t0 - start).as_secs_f64(),
            bootstrap_seconds: (t1 - t0).as_secs_f64(),
            device_seconds: (t2 - t1).as_secs_f64(),
            reconstruct_seconds: (t3 - t2).as_secs_f64(),
            fallback_seconds: (t4 - t3).as_secs_f64(),
            finish_seconds: (t5 - t4).as_secs_f64(),
        };
        Ok((result, report))
    }
}

// Pair directed edges, check the dihedral angles and walk the surface.
// A local in-sphere test alone cannot detect an extra component or a dent.
fn check_hull(p: &[Site], shell: &[[usize; 3]]) -> Result<(), String> {
    if shell.len() < 4 {
        return Err("missing Delaunay boundary".into());
    }
    let mut edges = Vec::with_capacity(shell.len() * 3);
    let mut boundary = vec![false; p.len()];
    for (id, face) in shell.iter().enumerate() {
        for side in 0..3 {
            let a = face[side];
            let b = face[(side + 1) % 3];
            boundary[a] = true;
            edges.push(([a.min(b), a.max(b)], id, side));
        }
    }
    edges.sort_unstable_by_key(|e| e.0);
    let mut adjacent = vec![[0; 3]; shell.len()];
    for group in edges.chunk_by(|x, y| x.0 == y.0) {
        let &[(_, i, u), (_, j, v)] = group else {
            return Err("non-manifold hull edge".into());
        };
        if shell[i][u] == shell[j][v] {
            return Err("inconsistent hull orientation".into());
        }
        let [a, b, c] = shell[i];
        let d = shell[j][(v + 2) % 3];
        if robust::orient3d(p[a], p[b], p[c], p[d]) < 0. {
            return Err("non-convex Delaunay boundary".into());
        }
        adjacent[i][u] = j;
        adjacent[j][v] = i;
    }
    let mut visited = vec![false; shell.len()];
    let mut stack = vec![0];
    while let Some(i) = stack.pop() {
        if !std::mem::replace(&mut visited[i], true) {
            stack.extend(adjacent[i]);
        }
    }
    if visited.contains(&false) {
        return Err("disconnected Delaunay boundary".into());
    }
    // On a closed triangulated sphere, E = 3F/2 and V - E + F = 2.
    if boundary.iter().filter(|&&b| b).count() != shell.len() / 2 + 2 {
        return Err("invalid Delaunay boundary topology".into());
    }
    Ok(())
}

/// Check point coverage, positive orientation, paired interior faces, local
/// Delaunay predicates and a single closed, locally convex hull in O(T log T).
/// Returns the number of boundary triangles.
///
/// # Errors
/// Returns a descriptive error if any orientation, conformity, coverage,
/// or local Delaunay check fails.
pub fn verify_delaunay(points: &[Point], tets: &[[usize; 4]]) -> Result<usize, String> {
    validate(points, 1, 1, 0)?;
    let p: Vec<_> = points.iter().copied().map(coord).collect();
    let mut used = vec![false; points.len()];
    let mut half_faces = Vec::with_capacity(tets.len() * 4);
    for (tid, &[a, b, c, d]) in tets.iter().enumerate() {
        for v in [a, b, c, d] {
            if v >= points.len() {
                return Err("vertex index out of bounds".into());
            }
            used[v] = true;
        }
        if robust::orient3d(p[a], p[b], p[c], p[d]) >= 0. {
            return Err(format!("non-positive orientation on tet {tid}"));
        }
        // Opposite vertex of face j in faces([a,b,c,d]) is [d, c, b, a][j].
        let opp = [d, c, b, a];
        for (j, mut f) in faces([a, b, c, d]).into_iter().enumerate() {
            let rev = (f[0] > f[1]) ^ (f[0] > f[2]) ^ (f[1] > f[2]);
            f.sort_unstable();
            half_faces.push((f, tid, opp[j], rev));
        }
    }
    if !used.iter().all(|&u| u) {
        return Err("missing input point in triangulation".into());
    }
    half_faces.sort_unstable_by_key(|r| r.0);
    let mut shell = Vec::new();
    for group in half_faces.chunk_by(|a, b| a.0 == b.0) {
        match group {
            &[(mut face, _, _, reversed)] => {
                if reversed {
                    face.swap(0, 1);
                }
                shell.push(face);
            }
            &[(_, t1, opp1, r1), (_, t2, opp2, r2)] => {
                if r1 == r2 {
                    return Err("duplicate face with same orientation".into());
                }
                let [a, b, c, d] = tets[t1];
                if robust::insphere(p[b], p[a], p[c], p[d], p[opp2]) > 0. {
                    return Err(format!(
                        "local Delaunay violation between tets {t1} and {t2}"
                    ));
                }
                let [e, f, g, h] = tets[t2];
                if robust::insphere(p[f], p[e], p[g], p[h], p[opp1]) > 0. {
                    return Err(format!(
                        "local Delaunay violation between tets {t2} and {t1}"
                    ));
                }
            }
            _ => return Err("non-manifold face incidence in Delaunay hull".into()),
        }
    }
    check_hull(&p, &shell)?;
    Ok(shell.len())
}

#[cfg(test)]
mod tests {
    use super::*;
    use robust::insphere;

    // Scan the snapshot independently of both adjacency walks. Cube corners
    // are inserted first so subsequent sites cannot change the convex hull.
    struct Scan {
        points: Vec<Site>,
        cells: Vec<[u32; 9]>,
    }

    impl CavityEngine for Scan {
        fn search(
            &mut self,
            updates: &[[u32; 9]],
            requests: &[[u32; 2]],
            out: &mut [[u32; 65]],
        ) -> Result<(), String> {
            for &row in updates {
                let slot = row[0] as usize;
                if slot >= self.cells.len() {
                    self.cells.resize(slot + 1, [u32::MAX; 9]);
                }
                self.cells[slot] = row;
            }
            // Vacated slots stay in the mirror until reused. Follow links
            // from a live slot and check the delta repaired both directions.
            let mut active = vec![false; self.cells.len()];
            let mut stack = vec![requests[0][1]];
            while let Some(slot) = stack.pop() {
                if std::mem::replace(&mut active[slot as usize], true) {
                    continue;
                }
                for &other in &self.cells[slot as usize][5..] {
                    assert!(self.cells[other as usize][5..].contains(&slot));
                    stack.push(other);
                }
            }
            // Leave the remaining queries for CPU fallback in each batch.
            for (&[i, _], result) in requests.iter().zip(out.iter_mut()).take(3) {
                let ids: Vec<_> = self
                    .cells
                    .iter()
                    .zip(&active)
                    .filter_map(|(c, &live)| live.then_some(c))
                    .filter(|c| c[4] != u32::MAX)
                    .filter(|c| {
                        let [a, b, c, d] =
                            [c[1], c[2], c[3], c[4]].map(|j| self.points[j as usize]);
                        insphere(b, a, c, d, self.points[i as usize]) > 0.
                    })
                    .map(|c| c[0])
                    .collect();
                result[0] = index(ids.len());
                for (id, rec) in ids.iter().zip(&mut result[1..]) {
                    *rec = *id;
                    for (face, n) in self.cells[*id as usize][5..].iter().enumerate() {
                        if !ids.contains(n) {
                            *rec |= 1 << (28 + face);
                        }
                    }
                }
            }
            Ok(())
        }
    }

    #[test]
    fn device_and_fallback_cavities_share_the_ordered_hull() {
        let mut points: Vec<Point> = (0..8)
            .map(|i| std::array::from_fn(|j| f64::from((i >> j) & 1)))
            .collect();
        let mut state = 3179_u64;
        points.extend((0..BOOTSTRAP + 8).map(|_| {
            std::array::from_fn(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                f64::from((state >> 32) as u32) / f64::from(u32::MAX)
            })
        }));
        let mut engine = Scan {
            points: points.iter().copied().map(coord).collect(),
            cells: Vec::new(),
        };
        let cpu = Triangulation::parallel_for_carving(&points, 1, 40000).unwrap();
        let (hybrid, stats) =
            Triangulation::accelerated(&points, 4, 40000, &[], 5, &mut engine).unwrap();
        assert_eq!(hybrid.cells(), cpu.cells());
        assert_eq!(hybrid.hull, cpu.hull);
        assert!(stats.committed > 0 && stats.retries > 0 && stats.batches > 1);
    }

    // Mock resident engine: applies half the remaining sites on a private Hull
    // and defers the rest (plus leaves explicit dead slots) to exercise
    // reconstruction and exact CPU fallback.
    struct MockResident {
        points: Vec<Site>,
        budget: usize,
        bootstrap: Option<usize>,
    }

    impl ResidentEngine for MockResident {
        fn bootstrap_sites(&self) -> Option<usize> {
            self.bootstrap
        }

        fn run_waves(
            &mut self,
            init_cells: &[[u32; 8]],
            rest_sites: &[u32],
            out_cells: &mut [[u32; 8]],
            out_deferred: &mut [u32],
        ) -> Result<ResidentRun, String> {
            let mut cells = Vec::with_capacity(init_cells.len());
            let mut free = Vec::new();
            let mut finite = 0usize;
            let mut hint = 0usize;
            let mut next = 0usize;
            for (slot, row) in init_cells.iter().enumerate() {
                if row[0] == u32::MAX {
                    cells.push(Cell::new([INF; 4]));
                    free.push(slot);
                } else {
                    let nodes = [
                        row[0] as usize,
                        row[1] as usize,
                        row[2] as usize,
                        if row[3] == u32::MAX {
                            INF
                        } else {
                            row[3] as usize
                        },
                    ];
                    let neighbours = [
                        row[4] as usize,
                        row[5] as usize,
                        row[6] as usize,
                        row[7] as usize,
                    ];
                    if nodes[3] != INF {
                        finite += 1;
                        hint = slot;
                    }
                    cells.push(Cell {
                        nodes,
                        neighbours,
                        born: next,
                    });
                    next += 1;
                }
            }
            let mut hull = Hull {
                cells,
                free,
                next,
                finite,
                hint,
                incident: vec![0; self.points.len()],
            };
            let split = rest_sites.len() / 2;
            for &s in &rest_sites[..split] {
                let patch = hull.plan(&self.points, s as usize, &[])?;
                hull.commit(patch, self.budget)?;
            }
            let mut dead = 0usize;
            for (slot, c) in hull.cells.iter().enumerate() {
                if c.born == INF {
                    out_cells[slot] = [u32::MAX; 8];
                    dead += 1;
                } else {
                    let mut row = [0u32; 8];
                    row[0..4].copy_from_slice(
                        &c.nodes.map(|v| if v == INF { u32::MAX } else { index(v) }),
                    );
                    row[4..8].copy_from_slice(&c.neighbours.map(index));
                    out_cells[slot] = row;
                }
            }
            let deferred = rest_sites.len() - split;
            out_deferred[..deferred].copy_from_slice(&rest_sites[split..]);
            Ok(ResidentRun {
                num_cells: hull.cells.len(),
                deferred,
                waves: 2,
                committed: split,
                conflicts: 1,
                dead,
            })
        }
    }

    #[test]
    fn resident_validation_matches_coordinate_and_duplicate_checks() {
        let mut points = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        for last in [
            [0., 0., 1.],
            [-0., 0., 0.],
            [1., 0., 0.],
            [1., 0., 1e-30],
            [1., 0., 1e-31],
            [1e31, 0., 0.],
            [f64::NAN, 1., 1.],
            [0., f64::INFINITY, 0.],
        ] {
            points[3] = last;
            assert_eq!(
                validate_resident(&points, 4, 100),
                validate(&points, 4, 100, 0)
            );
        }
    }

    #[test]
    fn resident_finish_preserves_cell_order_and_boundary_cycles() {
        let points = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0.2, 0.1, 0.3],
            [0.35, 0.27, 0.11],
            [0.26, 0.04, 0.2],
            [1.5, 0.8, 0.6],
            [-0.12, 0.4, 0.15],
        ];
        let p = points.map(coord);
        for split in [4, 6, 8, points.len()] {
            let mut hull = Hull::new(seed(&p).unwrap(), p.len()).unwrap();
            for i in 4..split {
                hull.commit(hull.plan(&p, i, &[]).unwrap(), 256).unwrap();
            }
            // Simulate the download, including a dead slot for reuse.
            hull.free.push(hull.cells.len());
            hull.cells.push(Cell::new([INF; 4]));
            hull.next = 0;
            for c in hull.cells.iter_mut().filter(|c| c.born != INF) {
                c.born = hull.next;
                hull.next += 1;
            }
            let first_repair = hull.next;
            for i in split..p.len() {
                hull.commit(hull.plan(&p, i, &[]).unwrap(), 256).unwrap();
            }
            let result = hull.finish_resident(&points, first_repair).unwrap();
            let reference = hull.finish(&points);
            assert_eq!(result.cells, reference.cells);
            assert_eq!(result.hull, reference.hull);
            assert_eq!(result.points, reference.points);
        }
    }

    #[test]
    fn resident_reconstruction_and_cpu_fallback_pass_delaunay_audit() {
        let mut points: Vec<Point> = (0..8)
            .map(|i| std::array::from_fn(|j| f64::from((i >> j) & 1)))
            .collect();
        let mut state = 9187_u64;
        points.extend((0..BOOTSTRAP + 64).map(|_| {
            std::array::from_fn(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                0.05 + 0.9 * (f64::from((state >> 32) as u32) / f64::from(u32::MAX))
            })
        }));
        let cpu = Triangulation::parallel_for_carving(&points, 1, 50_000).unwrap();
        let mut engine = MockResident {
            points: points.iter().copied().map(coord).collect(),
            budget: 50_000,
            bootstrap: None,
        };
        for size in [None, Some(BOOTSTRAP + 32), Some(usize::MAX)] {
            engine.bootstrap = size;
            let (res, report) =
                Triangulation::accelerated_resident(&points, 4, 50_000, &[], &mut engine).unwrap();
            let remaining = (points.len() - 4).saturating_sub(size.unwrap_or(BOOTSTRAP));
            assert_eq!(report.waves, 2);
            assert_eq!(report.gpu_committed, remaining / 2);
            assert_eq!(report.cpu_fallback, remaining - remaining / 2);
            let hull_faces = verify_delaunay(&points, res.cells()).unwrap();
            assert_eq!(hull_faces, cpu.hull.len());
            assert_eq!(res.cells().len(), cpu.cells().len());
        }
    }

    #[test]
    fn hull_audit_rejects_bad_coordinates_and_separate_shells() {
        let mut points = [[0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        let mut both = points.to_vec();
        both.extend(points.map(|[x, y, z]| [x + 3., y, z]));
        let tets = [[0, 1, 2, 3], [4, 5, 6, 7]];
        assert_eq!(verify_delaunay(&points, &tets[..1]).unwrap(), 4);
        assert_eq!(
            verify_delaunay(&both, &tets).unwrap_err(),
            "disconnected Delaunay boundary"
        );
        assert!(verify_delaunay(&[], &[]).is_err());
        points[1][0] = f64::NAN;
        assert!(verify_delaunay(&points, &tets[..1]).is_err());
    }

    #[test]
    fn hull_audit_rejects_a_concave_pair_with_an_empty_circumsphere() {
        let points = [
            [0.; 3],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [2., 2., -1.],
        ];
        let pair = [[0, 1, 2, 3], [0, 2, 1, 4]];
        assert_eq!(
            verify_delaunay(&points, &pair).unwrap_err(),
            "non-convex Delaunay boundary"
        );
    }

    #[test]
    fn verify_delaunay_rejects_non_delaunay_bipyramid() {
        let h = 3_f64.sqrt() / 2.;
        let points = [
            [1., 0., 0.],
            [-0.5, h, 0.],
            [-0.5, -h, 0.],
            [0., 0., 0.3],
            [0., 0., -0.3],
        ];
        // Three-tet triangulation is Delaunay; two-tet split violates insphere.
        let three = [[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]];
        let two = [[0, 1, 2, 3], [0, 2, 1, 4]];
        assert_eq!(verify_delaunay(&points, &three).unwrap(), 6);
        assert!(verify_delaunay(&points, &two).is_err());
    }
}
