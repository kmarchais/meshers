//! Run one release trial. Verification and publishing the arrays for hashing
//! take place after the timer stops.
mod device;
#[path = "../../../../crates/meshers-core/examples/schwarz_delaunay/regions.rs"]
mod regions;
mod selection;
use meshers_core::{
    Point, Tet,
    delaunay::{Triangulation, verify_delaunay},
    determinant, quality,
};
use serde_json::{Value, json};
use std::path::Path;
use std::time::Instant;

fn face([a, b, c]: [usize; 3]) -> ([u32; 3], bool) {
    let mut f = [a as u32, b as u32, c as u32];
    f.sort_unstable();
    let reverse = (a > b) ^ (b > c) ^ (a > c);
    (f, reverse)
}

fn audit(p: &[Point], cells: &[Tet], dir: &Path) -> Value {
    let mut used = vec![false; p.len()];
    let mut faces = Vec::with_capacity(cells.len() * 4);
    let mut q = Vec::with_capacity(cells.len());
    let mut volume = 0.;
    for &[a, b, c, d] in cells {
        let xyz = [a, b, c, d].map(|i| {
            used[i] = true;
            p[i]
        });
        let v = determinant(xyz) / 6.;
        assert!(v > 0.);
        volume += v;
        q.push(quality(xyz).powf(1.5));
        faces.extend([[a, c, b], [a, b, d], [a, d, c], [b, c, d]].map(face));
    }
    assert!(used.iter().all(|&b| b));
    faces.sort_unstable();
    let mut skin = Vec::new();
    for group in faces.chunk_by(|x, y| x.0 == y.0) {
        match group {
            [f] => skin.push(*f),
            [(_, r1), (_, r2)] if r1 != r2 => {}
            _ => panic!("invalid oriented incidence"),
        }
    }
    let mut expected: Vec<_> = regions::read::<3>(&dir.join("skin.bin"))
        .into_iter()
        .map(|r| face(r.map(|i| usize::try_from(i).unwrap())))
        .collect();
    expected.sort_unstable();
    assert!(skin == expected, "boundary mismatch");
    q.sort_unstable_by(f64::total_cmp);
    json!({"tet4":cells.len(),"nodes":p.len(),"boundary":skin.len(),"volume":volume,
        "min":q[0],"p01":q[q.len()/100],"median":q[q.len()/2],"below02":q.partition_point(|&v|v<0.2)})
}

fn indices(path: &Path) -> Vec<usize> {
    regions::read::<1>(path)
        .into_iter()
        .map(|[v]| usize::try_from(v).unwrap())
        .collect()
}

fn write(path: &Path, tets: &[Tet]) {
    let bytes: Vec<_> = tets
        .iter()
        .flatten()
        .flat_map(|&v| (v as u64).to_le_bytes())
        .collect();
    std::fs::write(path, bytes).unwrap();
}

fn schedule(args: &[String]) -> Result<device::Schedule, String> {
    let mut policy = device::Schedule::default();
    for pair in args.chunks(2) {
        let [flag, value] = pair else {
            return Err("missing schedule option value".into());
        };
        match flag.as_str() {
            "--scheduler" => {
                policy.device = match value.as_str() {
                    "host" => false,
                    "gpu" => true,
                    _ => return Err("scheduler must be host or gpu".into()),
                };
            }
            "--bootstrap" => {
                policy.bootstrap = Some(value.parse().map_err(|_| "invalid bootstrap site count")?);
            }
            "--retry-percent" => {
                policy.retry_percent = value
                    .parse()
                    .ok()
                    .filter(|&p| p < 100)
                    .ok_or("retry percent must be 0..99")?;
            }
            _ => return Err(format!("unknown schedule option {flag}")),
        }
    }
    Ok(policy)
}

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().collect();
    let dir = Path::new(&args[1]);
    let mode = &args[2];
    let threads: usize = args[3].parse().unwrap();
    let width: usize = args[4].parse().unwrap();
    if args.get(5).is_some_and(|s| s != "audit" && s != "skip") {
        return Err("expected audit or skip before schedule options".into());
    }
    if args.len() > 6 && !matches!(mode.as_str(), "cuda" | "cuda-regions") {
        return Err("schedule options require a resident CUDA mode".into());
    }
    let policy = schedule(args.get(6..).unwrap_or_default())?;
    let p: Vec<Point> = regions::read(&dir.join("points.bin"))
        .into_iter()
        .map(|v| v.map(f64::from_bits))
        .collect();
    assert!(p.len() < (1 << 28) && p.iter().flatten().all(|x| x.abs() < 16.));
    if policy
        .bootstrap
        .is_some_and(|n| n >= p.len().saturating_sub(4))
    {
        return Err("bootstrap must leave at least one site for CUDA".into());
    }
    let old: Vec<Tet> = regions::read(&dir.join("tets.bin"))
        .into_iter()
        .map(|v| v.map(|i| usize::try_from(i).unwrap()))
        .collect();
    if mode == "native" {
        println!("{}", audit(&p, &old, dir));
        return Ok(());
    }
    let order = indices(&dir.join("order.bin"));
    let hints = indices(&dir.join("hints.bin"));
    assert_eq!(p.len(), order.len());
    assert_eq!(p.len(), hints.len());
    let sites: Vec<_> = order
        .iter()
        .map(|&i| p[i].map(|x| (x * 2f64.powi(40)).round()))
        .collect();
    let capacity = p.len() * 12;
    let mut gpu = Value::Null;
    let start = Instant::now();
    let hull = match mode.as_str() {
        "cuda" | "cuda-regions" => {
            let max_wave = width.max(4096);
            let retry_percent = policy.retry_percent;
            let scheduler = if policy.device { "gpu" } else { "host" };
            let mut device = device::ResidentGpu::new(&sites, &hints, max_wave, capacity, policy)?;
            let init = start.elapsed().as_secs_f64();
            let (hull, report) = device::range(c"Resident fill", || {
                Triangulation::accelerated_resident(&sites, threads, capacity, &hints, &mut device)
            })?;
            if report.gpu_committed == 0 {
                return Err("no sites committed on the GPU".into());
            }
            gpu = json!({
                "init": init,
                "max_wave": max_wave,
                "bootstrap_sites": sites.len() - 4 - report.gpu_committed - report.cpu_fallback,
                "retry_percent": retry_percent,
                "scheduler": scheduler,
                "small_waves": device.small_waves,
                "peak_wave": device.peak_wave,
                "sm_count": device.sm_count,
                "report": report,
                "kernel_ms": device.kernel_ms,
                "transfer_ms": device.transfer_ms,
                "rejected": device.rejected,
                "allocated_bytes": device.allocated_bytes,
            });
            hull
        }
        "cuda-search" => {
            let mut device = device::Device::new(&sites, width, capacity)?;
            let init = start.elapsed().as_secs_f64();
            let (hull, stats) =
                Triangulation::accelerated(&sites, threads, capacity, &hints, width, &mut device)?;
            assert!(stats.committed > 0);
            gpu = json!({"init":init,"stats":stats,"kernel_ms":device.ms,"rejected":device.rejected,
                "allocated_bytes":sites.len()*24+capacity*36+width*268+65536*36});
            hull
        }
        "cpu" => Triangulation::parallel_with_hints(&sites, threads, capacity, &hints)?,
        _ => return Err("unknown mode".into()),
    };
    let fill = start.elapsed().as_secs_f64();
    let raw_hull = hull.into_cells();
    let new: Vec<_> = device::range(c"Restore node IDs", || {
        raw_hull.iter().map(|t| t.map(|i| order[i])).collect()
    });
    let use_device = mode == "cuda-regions";
    let select_start = Instant::now();
    let (out, removed, selection_stats) = if use_device {
        device::range(c"CUDA region selection", || {
            selection::cuda(&p, &old, &new, threads)
        })?
    } else {
        let (cells, count) = device::range(c"Region selection", || {
            selection::cpu(&p, &old, &new, threads)
        });
        (cells, count, Value::Null)
    };
    let selection_seconds = select_start.elapsed().as_secs_f64();
    let seconds = start.elapsed().as_secs_f64();
    assert!(removed > 0);
    let do_audit = args.get(5).is_some_and(|s| s == "audit");
    // Compare selectors on this exact hull. Separate CUDA fills can differ in cell order.
    let reference_seconds = if do_audit && use_device {
        let check = Instant::now();
        let (expected, count) = selection::cpu(&p, &old, &new, threads);
        let elapsed = check.elapsed().as_secs_f64();
        if removed != count || out != expected {
            return Err("GPU region selection differs from CPU on the same hull".into());
        }
        Some(elapsed)
    } else {
        None
    };
    let delaunay_hull_faces = if do_audit {
        Some(verify_delaunay(&sites, &raw_hull)?)
    } else {
        None
    };
    let metrics = if do_audit {
        audit(&p, &out, dir)
    } else {
        Value::Null
    };
    write(&dir.join("hull.bin"), &new);
    write(&dir.join("out.bin"), &out);
    println!(
        "{}",
        json!({"workers":threads,"fill":fill,"pass":seconds,"gpu":gpu,
        "selection_seconds":selection_seconds,"selection_gpu":selection_stats,
        "selector_reference_seconds":reference_seconds,"hull_tets":new.len(),
        "hull_faces":delaunay_hull_faces,"removed":removed,"added":out.len()+removed-old.len(),"metrics":metrics})
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[ignore = "requires a CUDA device with conditional graph support"]
    fn graph_scheduler_matches_cpu_through_retries_and_short_tails() {
        // Integer coordinates with no structured lattice ties. Compare the
        // connectivity independently of slot allocation and tet ordering.
        let mut seed = 9187_u64;
        let sites: Vec<Point> = (0..4096)
            .map(|_| {
                std::array::from_fn(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    f64::from((seed >> 32) as u32)
                })
            })
            .collect();
        let capacity = 12 * sites.len();
        let canonical = |hull: Triangulation| {
            let mut cells = hull.into_cells();
            verify_delaunay(&sites, &cells).unwrap();
            for tet in &mut cells {
                tet.sort_unstable();
            }
            cells.sort_unstable();
            cells
        };
        let expected = canonical(Triangulation::parallel_for_carving(&sites, 1, capacity).unwrap());
        // An odd cap exercises the partial warp in both discovery kernels.
        for (bootstrap, retry_percent) in [(1024, 0), (1024, 99), (4091, 75), (4092, 75)] {
            let policy = device::Schedule {
                bootstrap: Some(bootstrap),
                retry_percent,
                device: true,
            };
            let rest = sites.len() - 4 - bootstrap;
            let cap = if rest <= 1 { 1 } else { 513 };
            let mut engine = device::ResidentGpu::new(&sites, &[], cap, capacity, policy).unwrap();
            let (hull, report) =
                Triangulation::accelerated_resident(&sites, 1, capacity, &[], &mut engine).unwrap();
            assert_eq!(report.gpu_committed + report.cpu_fallback, rest);
            if rest <= 1 {
                assert_eq!(report.waves, rest);
            } else {
                assert!(report.gpu_conflicts > 0 && report.gpu_committed > 0);
                let expected_peak = if retry_percent == 0 {
                    256
                } else {
                    (64 * engine.sm_count).clamp(256, 513)
                };
                assert_eq!(engine.peak_wave, expected_peak);
            }
            assert_eq!(canonical(hull), expected);
        }
    }

    #[test]
    fn scheduling_is_opt_in_and_rejects_bad_options() {
        let parse =
            |s: &str| schedule(&s.split_whitespace().map(str::to_owned).collect::<Vec<_>>());
        let default = parse("").unwrap();
        assert_eq!(default.bootstrap, None);
        assert_eq!(default.retry_percent, 0);
        assert!(!default.device);
        assert!(!parse("--scheduler host").unwrap().device);
        assert!(parse("--scheduler gpu --retry-percent 0").unwrap().device);
        let both = parse("--bootstrap 8192 --retry-percent 65").unwrap();
        assert_eq!(both.bootstrap, Some(8192));
        assert_eq!(both.retry_percent, 65);
        for invalid in [
            "--scheduler unknown",
            "--scheduler",
            "--retry-percent 100",
            "--bootstrap -1",
            "--bootstrap",
            "--unknown 1",
        ] {
            assert!(parse(invalid).is_err());
        }
    }
}
