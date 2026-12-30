use crate::{Point, implicit::ScalarField};
use rayon::{ThreadPool, ThreadPoolBuilder, prelude::*};
use std::sync::OnceLock;

/// Resolve the CPU budget at the start of each mesh, including inside a
/// caller-supplied Rayon pool. Small grids have little work to distribute.
#[must_use]
pub fn automatic_threads(cells: [usize; 3]) -> usize {
    let available = crate::available_threads();
    let limit = if rayon::current_thread_index().is_some() {
        available.min(rayon::current_num_threads())
    } else {
        available
    };
    let work = cells.into_iter().fold(1usize, usize::saturating_mul);
    limit.min(work.div_ceil(128).max(2))
}

/// One lazy pool per generation, shared by sampling and all optimization passes.
pub(crate) struct Workers {
    pub(crate) limit: usize,
    pool: OnceLock<Result<ThreadPool, String>>,
}

impl Workers {
    pub(crate) fn new(limit: usize) -> Self {
        Self {
            limit,
            pool: OnceLock::new(),
        }
    }

    pub(crate) fn pool(&self) -> Result<Option<&ThreadPool>, String> {
        if self.limit <= 1 {
            return Ok(None);
        }
        self.pool
            .get_or_init(|| {
                ThreadPoolBuilder::new()
                    .num_threads(self.limit)
                    .build()
                    .map_err(|e| format!("CPU worker pool: {e}"))
            })
            .as_ref()
            .map(Some)
            .map_err(Clone::clone)
    }

    pub(crate) fn values(&self, field: &dyn ScalarField, points: &[Point]) -> Vec<f64> {
        if points.len() < 512 || self.limit <= 1 || !field.parallel_batches() {
            return field.values(points);
        }
        // Sampling can continue serially if the OS refuses more threads.
        let Ok(Some(pool)) = self.pool() else {
            return field.values(points);
        };
        let mut out = vec![0.; points.len()];
        let chunk = points.len().div_ceil(self.limit * 4).max(64);
        pool.install(|| {
            points
                .par_chunks(chunk)
                .zip(out.par_chunks_mut(chunk))
                .for_each(|(p, dst)| {
                    let values = field.values(p);
                    if values.len() == dst.len() {
                        dst.copy_from_slice(&values);
                    } else {
                        dst.fill(f64::NAN);
                    }
                });
        });
        out
    }

    pub(crate) fn gradients(
        &self,
        field: &dyn ScalarField,
        points: &[Point],
    ) -> Vec<Option<Point>> {
        if points.len() < 512 || self.limit <= 1 || !field.parallel_batches() {
            return field.gradients(points);
        }
        let Ok(Some(pool)) = self.pool() else {
            return field.gradients(points);
        };
        let mut out = vec![None; points.len()];
        let chunk = points.len().div_ceil(self.limit * 4).max(64);
        pool.install(|| {
            points
                .par_chunks(chunk)
                .zip(out.par_chunks_mut(chunk))
                .for_each(|(p, dst)| {
                    let grads = field.gradients(p);
                    if grads.len() == dst.len() {
                        dst.copy_from_slice(&grads);
                    } else {
                        dst.fill(Some([f64::NAN; 3]));
                    }
                });
        });
        out
    }

    pub(crate) fn values_and_gradients(
        &self,
        field: &dyn ScalarField,
        points: &[Point],
    ) -> (Vec<f64>, Vec<Option<Point>>) {
        if points.len() < 512 || self.limit <= 1 || !field.parallel_batches() {
            return field.values_and_gradients(points);
        }
        let Ok(Some(pool)) = self.pool() else {
            return field.values_and_gradients(points);
        };
        let mut vals = vec![0.; points.len()];
        let mut grads = vec![None; points.len()];
        let chunk = points.len().div_ceil(self.limit * 4).max(64);
        pool.install(|| {
            points
                .par_chunks(chunk)
                .zip(vals.par_chunks_mut(chunk))
                .zip(grads.par_chunks_mut(chunk))
                .for_each(|((p, v_dst), g_dst)| {
                    let (v, g) = field.values_and_gradients(p);
                    if v.len() == v_dst.len() && g.len() == g_dst.len() {
                        v_dst.copy_from_slice(&v);
                        g_dst.copy_from_slice(&g);
                    } else {
                        v_dst.fill(f64::NAN);
                        g_dst.fill(Some([f64::NAN; 3]));
                    }
                });
        });
        (vals, grads)
    }
}
