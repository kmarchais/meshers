//! Paired Tet4 repair benchmark on an unchanged, tagged STEP seed.
use meshers_cad::{Cells, Options, Surface, generate};
use meshers_core::{Point, Tet, cavity, determinant, min_dihedral, quality};
use std::{collections::BTreeMap, path::Path, time::Instant};

fn measure(points: &[Point], cells: &[Tet], surface: &[[usize; 3]]) -> f64 {
    let mut faces = BTreeMap::new();
    let mut volume = 0.;
    let mut angles = vec![];
    let mut q = vec![];
    let mut shape = vec![];
    for &[a, b, c, d] in cells {
        let p = [a, b, c, d].map(|i| points[i]);
        let det = determinant(p);
        assert!(det > 0.);
        volume += det / 6.;
        angles.push(min_dihedral(p));
        q.push(cavity::gamma(p));
        shape.push(quality(p).powf(1.5));
        for mut f in [[a, c, b], [a, b, d], [a, d, c], [b, c, d]] {
            let sign = (f[0] < f[1]) ^ (f[1] < f[2]) ^ (f[0] < f[2]);
            f.sort_unstable();
            let counts = faces.entry(f).or_insert([0u8; 2]);
            counts[usize::from(sign)] += 1;
            assert!(counts[usize::from(sign)] <= 1);
        }
    }
    for &mut_face in surface {
        let mut f = mut_face;
        let sign = (f[0] < f[1]) ^ (f[1] < f[2]) ^ (f[0] < f[2]);
        f.sort_unstable();
        let mut expected = [0; 2];
        expected[usize::from(sign)] = 1;
        assert_eq!(faces.remove(&f), Some(expected));
    }
    assert!(faces.values().all(|n| *n == [1, 1]));
    for v in [&mut angles, &mut q, &mut shape] {
        v.sort_by(f64::total_cmp);
    }
    println!(
        "nodes={} cells={} volume={volume:.9} gamma={:.6} p01={:.6} below035={} mmg={:.6} angle={:.4}",
        points.len(),
        cells.len(),
        q[0],
        q[q.len() / 100],
        q.iter().filter(|&&x| x < 0.35).count(),
        shape[0],
        angles[0]
    );
    volume
}

fn main() {
    for name in ["box", "plate", "notch", "tube"] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join(format!("../../benchmarks/cad/fixtures/{name}.step"));
        let seed = generate(&path, &Options::new(1.5)).unwrap();
        let (Cells::Tet4(t), Surface::Tri3(s)) = (seed.cells, seed.surface) else {
            panic!()
        };
        println!("{name}");
        let volume = measure(&seed.points, &t, &s);
        let mut times = vec![];
        for run in 0..6 {
            let (mut points, mut cells) = (seed.points.clone(), t.clone());
            let start = Instant::now();
            let edits = cavity::improve_mesh(&mut points, &mut cells, 0.35, 8, 128).unwrap();
            let elapsed = start.elapsed().as_secs_f64() * 1000.;
            if run > 0 {
                times.push(elapsed);
            }
            assert!(s.iter().flatten().all(|&i| points[i] == seed.points[i]));
            if run == 5 {
                assert!((measure(&points, &cells, &s) - volume).abs() < 1e-9 * volume);
                times.sort_by(f64::total_cmp);
                println!("edits={edits} median_ms={:.4} samples={times:?}", times[2]);
            }
        }
    }
}
