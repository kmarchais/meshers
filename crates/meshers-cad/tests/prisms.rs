// Copyright (c) 2026 Kevin Marchais

use meshers_cad::{Cells, Method, Options, Surface, generate};
use std::collections::BTreeSet;
use std::path::Path;

#[test]
fn sweep_methods_preserve_cell_order_volume_and_face_labels() {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks/cad/fixtures");
    for suffix in ["step", "iges"] {
        for (method, file, order, volume, faces) in [
            (Method::Prism, "box", 1, 384., 6),
            (
                Method::GradedPrism,
                "plate",
                2,
                384. - 9. * std::f64::consts::PI,
                7,
            ),
            (
                Method::LatticePrism,
                "plate",
                1,
                384. - 9. * std::f64::consts::PI,
                7,
            ),
            (Method::Annular, "tube", 2, 64. * std::f64::consts::PI, 4),
        ] {
            let options = Options {
                method,
                order,
                axial_layers: (method == Method::Prism).then_some(4),
                ..Options::new(1.0)
            };
            let mesh = generate(&fixtures.join(format!("{file}.{suffix}")), &options).unwrap();
            let facet_count = match (mesh.cells, mesh.surface, order) {
                (Cells::Tet4(tets), Surface::Tri3(tris), 1) if !tets.is_empty() => tris.len(),
                (Cells::Tet10(tets), Surface::Tri6(tris), 2) if !tets.is_empty() => {
                    assert!(mesh.diagnostics["minimum_jacobian_ratio"].as_f64().unwrap() > 0.);
                    tris.len()
                }
                _ => panic!("incorrect element types for {method:?}"),
            };
            if method == Method::Prism {
                assert_eq!(mesh.diagnostics["layers"], 4);
            }
            assert_eq!(facet_count, mesh.boundary_tags.len());
            assert_eq!(
                mesh.boundary_tags.into_iter().collect::<BTreeSet<_>>(),
                (1..=faces).collect()
            );
            assert!((mesh.diagnostics["volume"].as_f64().unwrap() / volume - 1.).abs() < 0.003);
        }
    }
}

#[test]
fn cavity_schedule_keeps_step_boundary_and_volume() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks/cad/fixtures/box.step");
    let mesh = generate(&path, &Options::new(2.)).unwrap();
    let (Cells::Tet4(mut cells), Surface::Tri3(tris)) = (mesh.cells, mesh.surface) else {
        panic!()
    };
    let mut points = mesh.points.clone();
    let edits = meshers_core::cavity::improve_mesh(&mut points, &mut cells, 1., 2, 100).unwrap();
    assert!(edits > 0);
    let mut skin = BTreeSet::new();
    let mut volume = 0.;
    for [a, b, c, d] in cells {
        let det = meshers_core::determinant([a, b, c, d].map(|i| points[i]));
        assert!(det > 0.);
        volume += det / 6.;
        for mut f in [[a, b, c], [a, b, d], [a, c, d], [b, c, d]] {
            f.sort_unstable();
            if !skin.insert(f) {
                skin.remove(&f);
            }
        }
    }
    assert!((volume - 384.).abs() < 1e-8);
    assert_eq!(skin.len(), tris.len());
    for mut f in tris {
        for v in f {
            assert_eq!(points[v], mesh.points[v]);
        }
        f.sort_unstable();
        assert!(skin.remove(&f));
    }
}

#[test]
fn cavity_schedule_protects_the_low_tail_and_target_count() {
    use meshers_core::cavity::{gamma, improve_mesh};
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks/cad/fixtures");
    for name in ["plate", "notch", "tube"] {
        let mut mesh =
            generate(&fixtures.join(format!("{name}.step")), &Options::new(1.5)).unwrap();
        let Cells::Tet4(mut cells) = mesh.cells else {
            panic!()
        };
        let measure = |p: &[[f64; 3]], t: &[[usize; 4]]| {
            let mut q: Vec<_> = t.iter().map(|t| gamma(t.map(|i| p[i]))).collect();
            q.sort_by(f64::total_cmp);
            (
                q[0],
                q[q.len() / 100],
                q.iter().filter(|&&q| q < 0.35).count(),
            )
        };
        let before = measure(&mesh.points, &cells);
        let edits = improve_mesh(&mut mesh.points, &mut cells, 0.35, 8, 128).unwrap();
        let after = measure(&mesh.points, &cells);
        assert!(
            after.0 >= before.0 && after.1 >= before.1 && after.2 <= before.2,
            "{name}: {before:?} -> {after:?}"
        );
        if name != "tube" {
            assert!(edits > 0 && after.0 > before.0);
        }
    }
}
