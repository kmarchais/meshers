use meshers_core::{
    GyroidOptions, determinant, fourier::Fourier, generate_gyroid,
    generate_gyroid_with_accelerator, implicit::ScalarField,
};
use meshers_wgpu::{Backends, Compute};
use rayon::prelude::*;
use std::time::Instant;

fn compare<A, B>(cpu: impl Fn() -> A, gpu: impl Fn() -> B) -> ((A, f64), (B, f64)) {
    fn timed<T>(f: &impl Fn() -> T, time: &mut f64) -> T {
        let start = Instant::now();
        let value = std::hint::black_box(f());
        *time = start.elapsed().as_secs_f64() * 1000.;
        value
    }
    let (mut a, mut b) = (cpu(), gpu());
    let mut left = [0.; 5];
    let mut right = [0.; 5];
    for i in 0..5 {
        if i % 2 == 0 {
            b = timed(&gpu, &mut right[i]);
            a = timed(&cpu, &mut left[i]);
        } else {
            a = timed(&cpu, &mut left[i]);
            b = timed(&gpu, &mut right[i]);
        }
    }
    println!("cpu_runs_ms={left:?} gpu_runs_ms={right:?}");
    left.sort_by(f64::total_cmp);
    right.sort_by(f64::total_cmp);
    ((a, left[2]), (b, right[2]))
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
    for entry in ["fourier", "laplacian"] {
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
    let ((cpu_signs, cpu_sampling), (result, sampling)) = compare(
        || {
            pool.install(|| {
                points
                    .par_iter()
                    .map(|&p| {
                        let v = field.value(p);
                        v > -1. && v < hi
                    })
                    .collect::<Vec<_>>()
            })
        },
        || gpu.classify(&field, &points, [-1., hi], 1e-4).unwrap(),
    );
    assert!(result.1 > 0);
    assert_eq!(cpu_signs, result.0);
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
    let ((cpu, cpu_ms), (mesh, smooth_ms)) = compare(
        || generate_gyroid(opts).unwrap(),
        || generate_gyroid_with_accelerator(opts, Some(&gpu)).unwrap(),
    );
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
    for t in &mesh.tets {
        assert!(determinant(t.map(|i| mesh.points[i])) > 0.);
    }
    println!(
        "sampling_ms={sampling:.4} rechecks={} tets={} threads={threads} cpu_sampling_ms={cpu_sampling:.4}",
        result.1,
        mesh.tets.len()
    );
    let (a, b) = (cpu.metrics(opts.threshold), mesh.metrics(opts.threshold));
    println!(
        "cpu_ms={cpu_ms:.3} gpu_ms={smooth_ms:.3} cpu_min={} gpu_min={} cpu_volume={} gpu_volume={} residual={}",
        a.mean_ratio_min, b.mean_ratio_min, a.volume, b.volume, b.maximum_surface_node_residual
    );
}
