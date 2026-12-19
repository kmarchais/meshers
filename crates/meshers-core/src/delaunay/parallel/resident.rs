//! Experimental trusted accelerator interface. Geometric decisions outside
//! the device filter (including the infinite hull) always use CPU predicates.
use super::{Cell, Hull, INF, Patch, Site, Triangulation, coord, faces, seed, validate};
use crate::Point;
use rayon::prelude::*;
use serde::Serialize;

const LIMIT: usize = 1 << 28;
const BOOTSTRAP: usize = 2048;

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
            let patch = hull.plan(&p, i, hints.get(i))?;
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
                .map(|&i| {
                    let start = hints
                        .get(i)
                        .and_then(|&v| hull.incident.get(v))
                        .copied()
                        .filter(|&id| hull.cells[id].born != INF && !hull.cells[id].exterior())
                        .unwrap_or(hull.hint);
                    [index(i), index(start)]
                })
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
                        (false, hull.plan(&p, i, hints.get(i)))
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
                        hull.plan(&p, i, hints.get(i))?
                    }
                };
                stats.retries += usize::from(!device);
                hull.commit_tracking(patch, budget, |slot| dirty.push(slot))?;
            }
        }
        Ok((hull.finish(points), stats))
    }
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
}
