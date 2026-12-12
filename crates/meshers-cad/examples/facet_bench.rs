//! Paired file-to-mesh benchmark at equal requested spacing.
use meshers_cad::{Cells, Method, Options, generate};
use meshers_core::{min_dihedral, quality};
use std::path::Path;
use std::time::Instant;

fn main() {
    for file in [
        "fixtures/box.step",
        "frustum/frustum.step",
        "frustum/frustum.iges",
        "tetrahedron/tetrahedron.step",
        "features/short-bevel.step",
    ] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../benchmarks/cad")
            .join(file);
        let mut times = [vec![], vec![]];
        for run in 0..6 {
            for j in [run % 2, 1 - run % 2] {
                let method = [Method::Polyhedral, Method::Faceted][j];
                let start = Instant::now();
                let result = generate(
                    &path,
                    &Options {
                        method,
                        ..Options::new(2.)
                    },
                );
                let elapsed = start.elapsed().as_secs_f64() * 1000.;
                let m = match result {
                    Ok(mesh) => mesh,
                    Err(e) => {
                        if run == 5 {
                            println!("{file} {method:?} rejected: {e}");
                        }
                        continue;
                    }
                };
                if run > 0 {
                    times[j].push(elapsed);
                }
                if run != 5 {
                    continue;
                }
                let Cells::Tet4(t) = m.cells else { panic!() };
                let mut shape: Vec<_> = t
                    .iter()
                    .map(|t| quality(t.map(|i| m.points[i])).powf(1.5))
                    .collect();
                shape.sort_by(f64::total_cmp);
                let angle = t
                    .iter()
                    .map(|t| min_dihedral(t.map(|i| m.points[i])))
                    .fold(180., f64::min);
                let d = &m.diagnostics;
                times[j].sort_by(f64::total_cmp);
                println!(
                    "{file} {method:?} ms={:.4} n={} t={} mmg={:.5} p01={:.5} angle={angle:.3} volume={:.8} missing={} splits={} fan={} fallback={}",
                    times[j][2],
                    m.points.len(),
                    t.len(),
                    shape[0],
                    shape[shape.len() / 100],
                    d["volume"].as_f64().unwrap(),
                    d.get("initial_missing_facets")
                        .unwrap_or(&serde_json::Value::Null),
                    d.get("recovery_splits").unwrap_or(&serde_json::Value::Null),
                    d.get("recovery_fan").unwrap_or(&serde_json::Value::Null),
                    d.get("faceted_fallback")
                        .unwrap_or(&serde_json::Value::Null)
                );
            }
        }
    }
}
