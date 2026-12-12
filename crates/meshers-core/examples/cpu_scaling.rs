use meshers_core::{AUTO_THREADS, automatic_threads, fourier::Fourier};
use meshers_core::{
    determinant,
    implicit::{self, Options, Region},
    quality,
};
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

fn main() {
    // cells, Fourier modes, optimization passes, measured rounds
    let args: Vec<usize> = std::env::args()
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    let arg = |i: usize, default| args.get(i).copied().unwrap_or(default);
    let cells = [arg(0, 16); 3];
    let modes = arg(1, 96);
    let passes = arg(2, 0);
    let repeats = arg(3, 5);
    assert!(modes >= 6 && repeats > 0);
    let f = field(modes);
    let opts = Options {
        cells,
        periodic: [true; 3],
        geometry_tolerance: 0.03,
        region: Region::Band {
            lower: -0.35,
            upper: 0.35,
        },
        optimize_passes: passes,
        ..Options::default()
    };
    let mut limits = vec![1, 4, 8, 12, meshers_core::available_threads()];
    limits.retain(|&t| t <= meshers_core::available_threads());
    limits.dedup();
    limits.push(AUTO_THREADS);
    let mut reference: Option<implicit::Output> = None;
    println!(
        "cells,modes,passes,round,request,limit,ms,nodes,tets,volume,min_quality,p01,wall,coverage"
    );
    for run in 0..=repeats {
        for &threads in &limits {
            let start = Instant::now();
            let m = implicit::generate(&f, Options { threads, ..opts }).unwrap();
            let ms = start.elapsed().as_secs_f64() * 1000.;
            if let Some(base) = &reference {
                assert_eq!(base.mesh.points, m.mesh.points);
                assert_eq!(base.mesh.tets, m.mesh.tets);
                assert_eq!(base.mesh.surface, m.mesh.surface);
                assert_eq!(base.periodic_pairs, m.periodic_pairs);
                assert_eq!(base.boundary_tags, m.boundary_tags);
            }
            let mut q: Vec<_> = m
                .mesh
                .tets
                .iter()
                .map(|t| {
                    let p = t.map(|i| m.mesh.points[i]);
                    assert!(determinant(p) > 0.);
                    quality(p).powf(1.5)
                })
                .collect();
            q.sort_by(f64::total_cmp);
            let d = &m.diagnostics;
            let (request, limit) = if threads == AUTO_THREADS {
                ("auto", automatic_threads(cells))
            } else {
                ("explicit", threads)
            };
            println!(
                "{},{modes},{passes},{run},{request},{limit},{ms:.4},{},{},{},{},{},{},{}",
                cells[0],
                m.mesh.points.len(),
                q.len(),
                d.volume,
                d.minimum_mmg_quality,
                q[q.len() / 100],
                d.maximum_sampled_surface_error,
                d.maximum_sampled_coverage_error
            );
            if reference.is_none() {
                reference = Some(m)
            }
        }
        limits.rotate_left(1);
    }
}
