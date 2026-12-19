//! Selection starts from the final hull, including any sites repaired by
//! adaptive CPU predicates. Both selectors consume the same physical points.
use crate::{device, regions};
use meshers_core::{Point, Tet};
use rayon::prelude::*;
use serde_json::{Value, json};

#[repr(C)]
#[derive(Default)]
struct Stats {
    bytes: u64,
    output: u32,
    removed: u32,
    invalid: u32,
    uncertain: u32,
    ms: [f32; 7],
}

unsafe extern "C" {
    fn select_regions(
        points: *const Point,
        vertices: u32,
        original: *const Tet,
        old: u32,
        hull: *const Tet,
        added: u32,
        tolerance: f64,
        out: *mut Tet,
        stats: *mut Stats,
    ) -> i32;
}

pub fn cpu(p: &[Point], old: &[Tet], new: &[Tet], threads: usize) -> (Vec<Tet>, usize) {
    if threads == 1 {
        return regions::select(p, old, new);
    }
    regions::select_with_sort(p, old, new, |faces| {
        device::range(c"Sort faces", || {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .expect("region worker pool")
                .install(|| faces.par_sort_unstable_by_key(|r| r.0));
        });
    })
}

pub fn cuda(
    p: &[Point],
    old: &[Tet],
    new: &[Tet],
    threads: usize,
) -> Result<(Vec<Tet>, usize, Value), String> {
    let n = old.len() + new.len();
    if p.is_empty() || p.len() > u32::MAX as usize || old.is_empty() || n > i32::MAX as usize / 4 {
        return Err("invalid CUDA region dimensions".into());
    }
    let mut out = vec![[0; 4]; n];
    let mut stats = Stats::default();
    // SAFETY: Point and Tet are contiguous arrays of four usize (Tet) or
    // three doubles (Point). The synchronous call can emit at most n cells.
    let code = unsafe {
        select_regions(
            p.as_ptr(),
            p.len() as u32,
            old.as_ptr(),
            old.len() as u32,
            new.as_ptr(),
            new.len() as u32,
            regions::MIN_GAIN,
            out.as_mut_ptr(),
            &mut stats,
        )
    };
    if stats.invalid != 0 {
        return Err("invalid vertex or nonmanifold face in GPU selection".into());
    }
    if code != 0 {
        return Err(format!("CUDA region selection failed: {code}"));
    }
    out.truncate(stats.output as usize);
    let [upload, emit, sort, connect, quality, compact, download] = stats.ms;
    let fallback = stats.uncertain != 0;
    let report = json!({
        "allocated_bytes": stats.bytes, "cpu_fallback": fallback,
        "upload_ms": upload, "faces_ms": emit, "sort_ms": sort, "connect_ms": connect,
        "quality_ms": quality, "compact_ms": compact, "download_ms": download,
    });
    let (cells, removed) = if fallback {
        drop(out);
        cpu(p, old, new, threads)
    } else {
        (out, stats.removed as usize)
    };
    Ok((cells, removed, report))
}

#[cfg(test)]
mod tests {
    use super::*;
    use meshers_core::quality;

    const TWO: [Tet; 2] = [[0, 1, 2, 3], [0, 2, 1, 4]];
    const THREE: [Tet; 3] = [[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]];

    fn points(height: f64) -> [Point; 5] {
        let h = 3_f64.sqrt() / 2.;
        [
            [1., 0., 0.],
            [-0.5, h, 0.],
            [-0.5, -h, 0.],
            [0., 0., height],
            [0., 0., -height],
        ]
    }

    fn check(p: &[Point], old: &[Tet], new: &[Tet], fallback: bool) {
        let (cells, removed, report) = cuda(p, old, new, 1).unwrap();
        assert_eq!(report["cpu_fallback"], fallback);
        assert_eq!((cells, removed), regions::select(p, old, new));
    }

    #[test]
    fn only_complete_improving_components_are_replaced() {
        let p = points(0.3);
        check(&p, &TWO, &THREE, false);
        check(&p, &THREE, &TWO, false);
        check(&p, &TWO, &TWO, false);
        check(&p, &TWO, &[], false);
        check(&p, &TWO, &THREE[..2], false);
        let mut inverted = THREE;
        inverted[0].swap(1, 2);
        // Flipping only one cell duplicates the orientation on shared faces.
        assert!(cuda(&p, &TWO, &inverted, 1).is_err());
        inverted[1].swap(0, 1);
        inverted[2].swap(0, 1);
        check(&p, &TWO, &inverted, false);
        assert!(cuda(&p, &TWO, &[THREE[0]; 2], 1).is_err());
        assert!(cuda(&p, &TWO, &[[1, 2, 3, 5]], 1).is_err());
    }

    #[test]
    fn compaction_preserves_mixed_region_order_across_blocks() {
        let mut p = Vec::new();
        let mut old = Vec::new();
        let mut new = Vec::new();
        for i in 0..1025 {
            let offset = p.len();
            p.extend(points(0.3));
            let shift = |t: Tet| t.map(|v| v + offset);
            old.extend(TWO.map(shift));
            let count = if i % 2 == 0 { 3 } else { 2 };
            new.extend_from_slice(&THREE.map(shift)[..count]);
        }
        new.reverse();
        check(&p, &old, &new, false);
    }

    #[test]
    fn uncertain_gain_replays_host_decision() {
        let (mut lo, mut hi) = (0.3, 2.);
        for _ in 0..60 {
            let mid = (lo + hi) / 2.;
            let p = points(mid);
            let worst = |ts: &[Tet]| {
                ts.iter()
                    .map(|t| quality(t.map(|v| p[v])))
                    .fold(f64::INFINITY, f64::min)
            };
            if worst(&THREE) > worst(&TWO) + regions::MIN_GAIN {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        check(&points(hi), &TWO, &THREE, true);
    }
}
