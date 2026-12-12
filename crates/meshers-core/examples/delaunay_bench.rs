//! Serial and parallel conflict search on identical point sets.
use meshers_core::{Point, delaunay, determinant, min_dihedral, quality};
use std::time::Instant;
fn main() {
    for (n, seed) in [(160, 7981_u64), (640, 7981), (1600, 3179)] {
        let mut state = seed;
        let mut p: Vec<Point> = (0..8)
            .map(|i| std::array::from_fn(|k| ((i >> k) & 1) as f64))
            .collect();
        p.extend((8..n).map(|_| {
            std::array::from_fn(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                (state >> 32) as f64 / u32::MAX as f64
            })
        }));
        let mut samples = [vec![], vec![]];
        let mut reference = None;
        for run in 0..6 {
            for j in [run % 2, 1 - run % 2] {
                let start = Instant::now();
                let m = delaunay::generate(&p, [1, 4][j], n * 12).unwrap();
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
                        "points={n} seed={seed} tets={} volume={volume:.10} mmg={:.6} p01={:.6} min_angle={angle:.5}",
                        m.tets.len(),
                        q[0],
                        q[q.len() / 100]
                    );
                    reference = Some((m.tets, m.surface));
                }
            }
        }
        for mut times in samples {
            times.sort_by(f64::total_cmp);
            println!("{:.4} ms {times:?}", times[2]);
        }
    }
}
