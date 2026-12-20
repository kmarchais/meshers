use meshers_core::{
    Point, determinant,
    implicit::{self, Options, Region, ScalarField},
    quality,
};
use meshers_cuda::{CudaFourier, Fourier};
use std::f64::consts::TAU;
use std::time::Instant;

fn field(n: usize) -> Fourier {
    // A gyroid plus low-amplitude periodic Fourier terms.
    let mut modes = vec![];
    for i in 0..3 {
        for sign in [1., -1.] {
            let mut m = [0., 0., 0., 0., 0.5];
            m[i] = TAU;
            m[(i + 1) % 3] = sign * TAU;
            modes.push(m);
        }
    }
    let mut seed = 451_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as f64 / u32::MAX as f64
    };
    for _ in 6..n {
        let mut m = [0.; 5];
        for v in &mut m[..3] {
            *v = ((7. * next()).floor() - 3.) * TAU;
        }
        m[3] = TAU * next();
        m[4] = 0.04 / (n as f64).sqrt();
        modes.push(m);
    }
    Fourier::new(modes).unwrap()
}
fn timed<T>(f: impl FnOnce() -> T) -> (T, f64) {
    let start = Instant::now();
    let result = std::hint::black_box(f());
    (result, start.elapsed().as_secs_f64() * 1000.)
}
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}
fn main() -> Result<(), String> {
    let modes = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "96".into())
        .parse()
        .unwrap();
    let cells = std::env::args()
        .nth(2)
        .map_or(Ok(16), |v| v.parse::<usize>())
        .map_err(|e| e.to_string())?;
    let threads = std::env::args()
        .nth(3)
        .map_or(Ok(meshers_core::automatic_threads([cells; 3])), |v| {
            v.parse::<usize>()
        })
        .map_err(|e| e.to_string())?;
    let f = field(modes);
    let (gpu, init) = timed(|| CudaFourier::new(f.clone()));
    let gpu = gpu?;
    let points: Vec<Point> = (0..65536)
        .map(|i| {
            [
                (i % 64) as f64 / 64.,
                (i / 64 % 64) as f64 / 64.,
                (i / 4096) as f64 / 16.,
            ]
        })
        .collect();
    let mut samples = [vec![], vec![]];
    let mut meshes = [vec![], vec![]];
    let mut max_error = 0_f64;
    let mut displacement = 0_f64;
    let mut reference: Option<implicit::Output> = None;
    let opts = Options {
        cells: [cells; 3],
        threads,
        periodic: [true; 3],
        geometry_tolerance: 0.03,
        region: Region::Band {
            lower: -0.35,
            upper: 0.35,
        },
        optimize_passes: 0,
        ..Options::default()
    };
    let exact = f.values(&points);
    for run in 0..6 {
        for j in [run % 2, 1 - run % 2] {
            let (values, ms) = timed(|| {
                if j == 0 {
                    f.values(&points)
                } else {
                    gpu.sample(&points).unwrap()
                }
            });
            for (&a, &b) in values.iter().zip(&exact) {
                assert!(a.is_finite());
                max_error = max_error.max((a - b).abs());
            }
            if run > 0 {
                samples[j].push(ms);
            }
            let (out, ms) = timed(|| {
                if j == 0 {
                    implicit::generate(&f, opts)
                } else {
                    implicit::generate(&gpu, opts)
                }
            });
            let out = out.map_err(|e| e.to_string())?;
            if run > 0 {
                meshes[j].push(ms);
            }
            if let Some(base) = &reference {
                if base.mesh.tets != out.mesh.tets
                    || base.mesh.surface != out.mesh.surface
                    || base.periodic_pairs != out.periodic_pairs
                    || base.boundary_tags != out.boundary_tags
                    || base.mesh.points.len() != out.mesh.points.len()
                {
                    return Err("mesh topology differs".into());
                }
                for (p, q) in base.mesh.points.iter().zip(&out.mesh.points) {
                    for k in 0..3 {
                        displacement = displacement.max((p[k] - q[k]).abs());
                    }
                }
                assert!((base.diagnostics.volume - out.diagnostics.volume).abs() < 1e-10);
                assert!(
                    (base.diagnostics.minimum_mmg_quality - out.diagnostics.minimum_mmg_quality)
                        .abs()
                        < 1e-10
                );
            }
            if run == 0 {
                let mut shape: Vec<_> = out
                    .mesh
                    .tets
                    .iter()
                    .map(|t| {
                        let p = t.map(|i| out.mesh.points[i]);
                        assert!(determinant(p) > 0.);
                        quality(p).powf(1.5)
                    })
                    .collect();
                shape.sort_by(f64::total_cmp);
                let d = &out.diagnostics;
                println!(
                    "backend={j} modes={modes} nodes={} tets={} volume={:.10} mmg={:.6} p01={:.6} wall={:.7} coverage={:.7}",
                    out.mesh.points.len(),
                    out.mesh.tets.len(),
                    d.volume,
                    d.minimum_mmg_quality,
                    shape[shape.len() / 100],
                    d.maximum_sampled_surface_error,
                    d.maximum_sampled_coverage_error
                );
            }
            if reference.is_none() {
                reference = Some(out);
            }
        }
    }
    assert!(max_error < 1e-12 && displacement < 1e-10);
    gpu.check()?;
    println!("cpu_runs_ms={:?} gpu_runs_ms={:?}", meshes[0], meshes[1]);
    println!(
        "modes={modes} cells={cells} threads={threads} init_ms={init:.4} serial_sample_ms={:.4} gpu_sample_ms={:.4} cpu_mesh_ms={:.4} gpu_mesh_ms={:.4} max_error={max_error:e} max_delta={displacement:e}",
        median(&mut samples[0]),
        median(&mut samples[1]),
        median(&mut meshes[0]),
        median(&mut meshes[1])
    );
    Ok(())
}
