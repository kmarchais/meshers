// Copyright (c) 2026 Kevin Marchais

use meshers_cad::{Cells, Mesh, Method, Options, Surface, generate};
use meshers_core::{determinant, quadratic};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

fn options(method: Method, size: f64, budget: usize, order: usize) -> Options {
    Options {
        method,
        size,
        max_tetrahedra: budget,
        order,
        ..Options::default()
    }
}

fn fixture(name: &str, options: &Options) -> Result<Mesh, String> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../benchmarks/cad")
        .join(name);
    generate(&path, options)
}

fn oriented(mut face: Vec<usize>) -> Vec<usize> {
    let start = face.iter().enumerate().min_by_key(|(_, v)| *v).unwrap().0;
    face.rotate_left(start);
    face
}

fn check_exterior(mesh: &Mesh, face_count: usize) {
    // Cancel oppositely wound cell faces and compare the remaining oriented exterior to the export.
    let mut exterior = BTreeSet::new();
    let mut count = BTreeMap::new();
    let mut add = |face: Vec<usize>| {
        let mut key = face.clone();
        key.sort_unstable();
        let n = count.entry(key).or_insert(0);
        *n += 1;
        assert!(*n <= 2);
        let mut reverse = face.clone();
        reverse.reverse();
        if !exterior.remove(&oriented(reverse)) {
            assert!(exterior.insert(oriented(face)));
        }
    };
    let tet_faces = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];
    let mut tet = |c: &[usize]| {
        assert!(determinant([0, 1, 2, 3].map(|i| mesh.points[c[i]])) > 0.);
        for face in tet_faces {
            add(face.map(|i| c[i]).to_vec());
        }
    };
    match &mesh.cells {
        Cells::Tet4(cells) => {
            for c in cells {
                tet(c);
            }
        }
        Cells::Tet10(cells) => {
            for c in cells {
                tet(c);
                for (i, [a, b]) in quadratic::EDGES.into_iter().enumerate() {
                    let midpoint =
                        std::array::from_fn(|d| (mesh.points[c[a]][d] + mesh.points[c[b]][d]) / 2.);
                    assert_eq!(mesh.points[c[i + 4]], midpoint);
                }
            }
        }
        Cells::Hex8(cells) => {
            for c in cells {
                for f in [
                    [0, 3, 2, 1],
                    [4, 5, 6, 7],
                    [0, 1, 5, 4],
                    [1, 2, 6, 5],
                    [2, 3, 7, 6],
                    [3, 0, 4, 7],
                ] {
                    add(f.map(|i| c[i]).to_vec());
                }
            }
            assert!(mesh.diagnostics["minimum_jacobian_bound"].as_f64().unwrap() > 0.);
        }
    }
    let masks = mesh.constraint_masks.as_ref().unwrap();
    let mut boundary = BTreeSet::new();
    let mut tags = BTreeSet::new();
    let mut check = |face: &[usize], corners: usize, tag: u32| {
        assert_eq!(
            face.iter().fold(u32::MAX, |m, &v| m & masks[v]),
            1 << (tag - 1)
        );
        assert!(boundary.insert(oriented(face[..corners].to_vec())));
        tags.insert(tag);
    };
    match &mesh.surface {
        Surface::Tri3(faces) => {
            assert_eq!(faces.len(), mesh.boundary_tags.len());
            for (f, &t) in faces.iter().zip(&mesh.boundary_tags) {
                check(f, 3, t);
            }
        }
        Surface::Tri6(faces) => {
            assert_eq!(faces.len(), mesh.boundary_tags.len());
            for (f, &t) in faces.iter().zip(&mesh.boundary_tags) {
                check(f, 3, t);
            }
        }
        Surface::Quad4(faces) => {
            assert_eq!(faces.len(), mesh.boundary_tags.len());
            for (f, &t) in faces.iter().zip(&mesh.boundary_tags) {
                check(f, 4, t);
            }
        }
    }
    assert_eq!(tags, (1..=face_count as u32).collect());
    assert_eq!(boundary, exterior);
}

#[test]
fn planar_exchange_exteriors_and_volume() {
    for suffix in ["step", "iges"] {
        for (method, file, order, faces, volume) in [
            (Method::Faceted, "frustum/frustum", 1, 6, 112.),
            (Method::Faceted, "fixtures/box", 2, 6, 384.),
            (Method::Faceted, "tetrahedron/tetrahedron", 1, 4, 36.),
            (Method::Mapped, "frustum/frustum", 2, 6, 112.),
            (Method::MappedHex8, "frustum/frustum", 1, 6, 112.),
            (Method::Polyhedral, "tetrahedron/tetrahedron", 2, 4, 36.),
        ] {
            let mesh = fixture(
                &format!("{file}.{suffix}"),
                &options(method, 2., 10_000, order),
            )
            .unwrap();
            check_exterior(&mesh, faces);
            assert!((mesh.diagnostics["volume"].as_f64().unwrap() - volume).abs() < 1e-5);
        }
    }
}

#[test]
fn orthogonal_exchange_cavity_and_rotated_stair_at_exact_budget() {
    for suffix in ["step", "iges"] {
        for (file, budget, volume, faces) in [
            ("generalization/sealed-housing", 6624, 7188., 12),
            (
                "generalization/orthogonal-holdout/rotated-stair",
                768,
                552.,
                16,
            ),
        ] {
            let path = format!("{file}.{suffix}");
            let mesh = fixture(&path, &options(Method::Orthogonal, 2., budget, 1)).unwrap();
            let Cells::Tet4(tets) = &mesh.cells else {
                panic!("Expected Tet4");
            };
            assert_eq!(tets.len(), budget);
            check_exterior(&mesh, faces);
            assert!((mesh.diagnostics["volume"].as_f64().unwrap() - volume).abs() < 1e-6);
            assert!(
                fixture(&path, &options(Method::Orthogonal, 2., budget - 1, 1))
                    .err()
                    .unwrap()
                    .contains("max_tetrahedra")
            );
        }
    }
}

#[test]
fn annular_exchange_has_shared_seam_and_exact_axial_count() {
    for suffix in ["step", "iges"] {
        let mut opts = options(Method::AnnularHex8, 2., 10_000, 1);
        opts.chord_tolerance = Some(0.01);
        let mesh = fixture(&format!("fixtures/tilted-offset-tube.{suffix}"), &opts).unwrap();
        check_exterior(&mesh, 4);
        let counts = &mesh.diagnostics["grid_cells"];
        assert_eq!(counts[2], 2);
        let sectors = counts[1].as_u64().unwrap() as f64;
        assert!(5.0 * (1. - (std::f64::consts::PI / sectors).cos()) <= 0.01);
        let volume = mesh.diagnostics["volume"].as_f64().unwrap();
        assert!((volume / (64. * std::f64::consts::PI) - 1.).abs() < 0.005);
    }
}

#[test]
fn short_bevel_uses_the_same_cells_and_tags_as_plane_clipping() {
    for order in [1, 2] {
        let run = |method| {
            fixture(
                "features/short-bevel.step",
                &options(method, 2., 10_000, order),
            )
            .unwrap()
        };
        let base = run(Method::Polyhedral);
        let mesh = run(Method::Faceted);
        assert_eq!(mesh.diagnostics["backend"], "cad-polyhedral");
        assert_eq!(mesh.diagnostics["faceted_fallback"], "short CAD edge");
        assert_eq!(base.points, mesh.points);
        assert_eq!(base.boundary_tags, mesh.boundary_tags);
        assert_eq!(base.constraint_masks, mesh.constraint_masks);
        match (base.cells, mesh.cells) {
            (Cells::Tet4(a), Cells::Tet4(b)) => assert_eq!(a, b),
            (Cells::Tet10(a), Cells::Tet10(b)) => assert_eq!(a, b),
            _ => panic!("inconsistent order"),
        }
    }
}
