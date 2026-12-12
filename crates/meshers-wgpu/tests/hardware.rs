use meshers_core::{
    GyroidOptions, Point, determinant, fourier::Fourier, generate_gyroid,
    generate_gyroid_with_accelerator, implicit::ScalarField, quality,
};
use meshers_wgpu::{Backends, Compute};
use rayon::prelude::*;
use robust::{Coord3D, insphere};
use std::time::Instant;

fn coord([x, y, z]: Point) -> Coord3D<f64> {
    Coord3D { x, y, z }
}

fn median<T>(mut f: impl FnMut() -> T) -> (T, f64) {
    let mut result = f();
    let mut times = [0.; 5];
    for t in &mut times {
        let start = Instant::now();
        result = std::hint::black_box(f());
        *t = start.elapsed().as_secs_f64() * 1000.;
    }
    times.sort_by(f64::total_cmp);
    (result, times[2])
}

#[test]
fn validate_shader_without_hardware() {
    use wgpu::naga::{
        front::wgsl,
        valid::{Capabilities, ValidationFlags, Validator},
    };
    let module = wgsl::parse_str(include_str!("../src/mesh.wgsl")).unwrap();
    Validator::new(ValidationFlags::all(), Capabilities::empty())
        .validate(&module)
        .unwrap();
    for entry in ["fourier", "inspect", "laplacian"] {
        assert!(module.entry_points.iter().any(|ep| ep.name == entry));
    }
}

#[test]
#[ignore = "requires a physical GPU"]
fn hardware() {
    let backend = match std::env::var("MESHERS_TEST_BACKEND").as_deref() {
        Ok("metal") => Backends::METAL,
        Ok("dx12") => Backends::DX12,
        Ok("vulkan") => Backends::VULKAN,
        Err(_) => Backends::PRIMARY,
        _ => panic!("expected metal, vulkan or dx12"),
    };
    let start = Instant::now();
    let gpu = if std::env::var_os("MESHERS_TEST_LOW_POWER").is_some() {
        Compute::with_preference(backend, meshers_wgpu::PowerPreference::LowPower)
    } else {
        Compute::new(backend)
    }
    .unwrap();
    println!(
        "{} setup {:.3} ms",
        gpu.name,
        start.elapsed().as_secs_f64() * 1000.
    );
    let field = Fourier::new(
        (1..=96)
            .map(|i| [i as f64 / 96., 2., -3., 0., 1. / 96.])
            .collect(),
    )
    .unwrap();
    let points: Vec<_> = (0..65536)
        .map(|i| {
            [
                (i % 64) as f64 / 64.,
                (i / 64 % 64) as f64 / 64.,
                (i / 4096) as f64 / 16.,
            ]
        })
        .collect();
    let reference = field.values(&points);
    let hi = reference[100];
    let threads = meshers_core::automatic_threads([16; 3]);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap();
    let (cpu_signs, cpu_sampling) = median(|| {
        pool.install(|| {
            points
                .par_iter()
                .map(|&p| {
                    let v = field.value(p);
                    v > -1. && v < hi
                })
                .collect::<Vec<_>>()
        })
    });
    let (result, sampling) = median(|| gpu.classify(&field, &points, [-1., hi], 1e-4).unwrap());
    assert!(result.1 > 0);
    assert_eq!(cpu_signs, result.0);
    let unit = [[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]];
    assert!(gpu.inspect(&unit, [0.25; 3]).unwrap()[0][1] > 0.);
    assert!(gpu.inspect(&unit, [2.; 3]).unwrap()[0][1] < 0.);
    assert!(gpu.inspect(&unit, [f64::NAN; 3]).is_err());
    for (inside, x) in result.0.iter().zip(reference) {
        assert_eq!(*inside, x > -1. && x < hi);
    }
    assert!(gpu.classify(&field, &[], [0., 1.], 0.).is_err());
    let opts = GyroidOptions {
        resolution: 16,
        threshold: 0.8,
        optimize_passes: 1,
        post_optimize_passes: 0,
        ..Default::default()
    };
    let (cpu, cpu_ms) = median(|| generate_gyroid(opts).unwrap());
    let (mesh, smooth_ms) = median(|| generate_gyroid_with_accelerator(opts, Some(&gpu)).unwrap());
    assert_eq!(mesh.tets, cpu.tets);
    assert_eq!(mesh.surface, cpu.surface);
    assert!(mesh.periodicity().into_iter().all(|v| v));
    let before = generate_gyroid(GyroidOptions {
        optimize_passes: 0,
        ..opts
    })
    .unwrap();
    assert!(before.points != mesh.points);
    for &v in before.surface.iter().flatten() {
        assert_eq!(before.points[v], mesh.points[v]);
    }
    let cells: Vec<_> = mesh
        .tets
        .iter()
        .map(|t| t.map(|i| mesh.points[i]))
        .collect();
    let q = [0.3751, 0.2502, 0.653];
    let (scores, inspect_ms) = median(|| gpu.inspect(&cells, q).unwrap());
    let (truth, cpu_inspect) = median(|| {
        pool.install(|| {
            cells
                .par_iter()
                .map(|&tet| {
                    let [a, b, c, d] = tet.map(coord);
                    (quality(tet), insphere(b, a, c, d, coord(q)) > 0.)
                })
                .collect::<Vec<_>>()
        })
    });
    let mut errors = 0;
    let mut error = 0.0_f64;
    assert_eq!(scores.len(), cells.len());
    for ((tet, [ratio, score]), (exact, conflict)) in cells.iter().zip(scores).zip(truth) {
        assert!(determinant(*tet) > 0.);
        error = error.max((f64::from(ratio) - exact).abs());
        if (score > 0.) != conflict {
            errors += 1
        }
    }
    println!(
        "sampling_ms={sampling:.4} rechecks={} tets={} inspect_ms={inspect_ms:.4} threads={threads} cpu_sampling_ms={cpu_sampling:.4} cpu_inspect_ms={cpu_inspect:.4} conflict_errors={errors} max_quality_error={error:.6e}",
        result.1,
        cells.len()
    );
    let (a, b) = (cpu.metrics(opts.threshold), mesh.metrics(opts.threshold));
    println!(
        "cpu_ms={cpu_ms:.3} gpu_ms={smooth_ms:.3} cpu_min={} gpu_min={} cpu_volume={} gpu_volume={} residual={}",
        a.mean_ratio_min, b.mean_ratio_min, a.volume, b.volume, b.maximum_surface_node_residual
    );
    assert!(error < 1e-3);
    assert!(errors < cells.len() / 100);
    check_delaunay(&gpu, &pool);
}

fn check_delaunay(gpu: &Compute, pool: &rayon::ThreadPool) {
    // Same 1,600-point cloud as the CPU conflict benchmark. Use the next
    // point in the sequence as a query against the final live cells.
    let mut state = 3179_u64;
    let mut points: Vec<Point> = (0..8)
        .map(|i| std::array::from_fn(|k| ((i >> k) & 1) as f64))
        .collect();
    points.extend((8..=1600).map(|_| {
        std::array::from_fn(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as f64 / u32::MAX as f64
        })
    }));
    let q = points.pop().unwrap();
    let mesh = meshers_core::delaunay::generate(&points, 4, 19200).unwrap();
    let cells: Vec<_> = mesh
        .tets
        .iter()
        .map(|t| t.map(|i| mesh.points[i]))
        .collect();
    let (truth, cpu_ms) = median(|| {
        pool.install(|| {
            cells
                .par_iter()
                .map(|&tet| {
                    let [a, b, c, d] = tet.map(coord);
                    (quality(tet), insphere(b, a, c, d, coord(q)) > 0.)
                })
                .collect::<Vec<_>>()
        })
    });
    let (scores, gpu_ms) = median(|| gpu.inspect(&cells, q).unwrap());
    assert_eq!(scores.len(), truth.len());
    let conflicts = truth.iter().filter(|x| x.1).count();
    assert!(conflicts > 0 && conflicts < truth.len());
    let mismatches = scores
        .iter()
        .zip(&truth)
        .filter(|(s, t)| (s[1] > 0.) != t.1)
        .count();
    println!(
        "cloud_cells={} conflicts={conflicts} mismatches={mismatches} cpu_ms={cpu_ms:.4} gpu_ms={gpu_ms:.4}",
        cells.len()
    );
    assert_eq!(mismatches, 0);
}
