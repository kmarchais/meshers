//! Reference scans and local cavity construction on identical point sets.
use meshers_core::{Point, delaunay, determinant, min_dihedral, quality};
use std::f64::consts::TAU;
use std::time::Instant;

fn main() {
    for (n, seed, schwarz) in [
        (160, 7981_u64, false),
        (640, 7981, false),
        (1600, 3179, false),
        (4096, 5719, false),
        (4096, 5719, true),
    ] {
        let mut state = seed;
        let mut p: Vec<Point> = (0..8)
            .map(|i| std::array::from_fn(|k| ((i >> k) & 1) as f64))
            .collect();
        // Keep the eight corners for an independent unit-volume check.
        // The band changes the placement of sites, not the domain being filled.
        while p.len() < n {
            let site: Point = std::array::from_fn(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                (state >> 32) as f64 / u32::MAX as f64
            });
            if !schwarz || site.iter().map(|x| (TAU * x).cos()).sum::<f64>().abs() <= 0.1 {
                p.push(site);
            }
        }
        let mut samples = [vec![], vec![], vec![], vec![]];
        let mut reference = None;
        for run in 0..6 {
            for j in if run % 2 == 0 {
                [0, 1, 2, 3]
            } else {
                [3, 2, 1, 0]
            } {
                let start = Instant::now();
                let generate = if j < 2 {
                    delaunay::generate
                } else {
                    delaunay::generate_parallel
                };
                let m = generate(&p, [1, 4][j % 2], n * 12).unwrap();
                let ms = start.elapsed().as_secs_f64() * 1000.;
                if run > 0 {
                    samples[j].push(ms);
                }
                if let Some((t, s)) = &reference {
                    assert_eq!(&m.tets, t);
                    assert_eq!(&m.surface, s);
                } else {
                    let mut q = Vec::new();
                    let mut angle = 180_f64;
                    let mut volume = 0.;
                    for t in &m.tets {
                        let xyz = t.map(|i| p[i]);
                        let v = determinant(xyz) / 6.;
                        assert!(v > 0.);
                        volume += v;
                        q.push(quality(xyz).powf(1.5));
                        angle = angle.min(min_dihedral(xyz));
                    }
                    q.sort_by(f64::total_cmp);
                    assert!((volume - 1.).abs() < 1e-10);
                    assert_eq!(m.surface.len(), 12);
                    println!(
                        "points={n} seed={seed} schwarz={schwarz} tets={} volume={volume:.10} mmg={:.6} p01={:.6} min_angle={angle:.5}",
                        m.tets.len(),
                        q[0],
                        q[q.len() / 100]
                    );
                    reference = Some((m.tets, m.surface));
                }
            }
        }
        for (label, mut times) in ["scan-1", "scan-4", "local-1", "local-4"]
            .into_iter()
            .zip(samples)
        {
            times.sort_by(f64::total_cmp);
            println!("{label} {:.4} ms {times:?}", times[2]);
        }
    }
}
