// Copyright (c) 2026 Kevin Marchais

use meshers_cad::{SurfaceOptions, generate_surface};
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::f64::consts::PI;
use std::path::Path;

fn area(points: &[[f64; 3]], [a, b, c]: [usize; 3]) -> f64 {
    let (a, b, c) = (points[a], points[b], points[c]);
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    0.5 * n.iter().map(|x| x * x).sum::<f64>().sqrt()
}

#[test]
fn surfaces_keep_face_tags_volume_and_planar_faces() {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks/cad/fixtures");
    for suffix in ["step", "iges"] {
        for (file, volume, faces) in [
            ("box", 384., 6),
            ("plate", 384. - 9. * PI, 7),
            ("tube", 64. * PI, 4),
        ] {
            let options = SurfaceOptions::new(1.0);
            let tolerance = 0.05;
            let path = fixtures.join(format!("{file}.{suffix}"));
            let mesh = generate_surface(&path, &options).unwrap();
            let d = &mesh.diagnostics;
            assert!(matches!(
                d["seed_method"].as_str(),
                Some("prism" | "annular" | "revolution")
            ));
            assert_eq!(mesh.triangles.len(), mesh.face_tags.len());

            // The same file gives the same mesh.
            let again = generate_surface(&path, &options).unwrap();
            assert_eq!(again.points, mesh.points, "{file}.{suffix}");
            assert_eq!(again.triangles, mesh.triangles, "{file}.{suffix}");
            assert_eq!(
                mesh.face_tags.iter().copied().collect::<BTreeSet<_>>(),
                (1..=faces).collect(),
                "{file}.{suffix}"
            );

            // Closed and consistently wound: every directed edge once, with its twin.
            let mut directed = HashSet::new();
            for t in &mesh.triangles {
                for k in 0..3 {
                    assert!(directed.insert((t[k], t[(k + 1) % 3])), "{file}.{suffix}");
                }
            }
            let open = directed
                .iter()
                .filter(|&&(a, b)| !directed.contains(&(b, a)))
                .count();
            assert_eq!(open, 0, "{file}.{suffix}: open edges");

            // Within the tolerance of the tessellation, whose own chord is a fifth
            // of it: the exact volume moves by at most 1.2 tolerances times the area.
            assert!(d["maximum_surface_error_mm"].as_f64().unwrap() <= tolerance);
            assert!(d["maximum_coverage_error_mm"].as_f64().unwrap() <= tolerance);
            let surface: f64 = mesh.triangles.iter().map(|&t| area(&mesh.points, t)).sum();
            let error = (d["volume"].as_f64().unwrap() - volume).abs();
            assert!(
                error <= 1.2 * tolerance * surface,
                "{file}.{suffix}: {error}"
            );

            // Planar faces stay planar: every vertex of a planar face lies on its
            // coordinate plane, so no edge between two faces was rounded.
            let mut by_face: BTreeMap<u32, Vec<[f64; 3]>> = BTreeMap::new();
            for (t, &tag) in mesh.triangles.iter().zip(&mesh.face_tags) {
                by_face
                    .entry(tag)
                    .or_default()
                    .extend(t.map(|i| mesh.points[i]));
            }
            let planar = by_face
                .values()
                .filter(|points| {
                    (0..3).any(|axis| {
                        let (lo, hi) = points.iter().fold((f64::MAX, f64::MIN), |(lo, hi), p| {
                            (lo.min(p[axis]), hi.max(p[axis]))
                        });
                        hi - lo < 1e-9
                    })
                })
                .count();
            let expected = match file {
                "box" => 6,
                "plate" => 6,
                _ => 2,
            };
            assert_eq!(planar, expected, "{file}.{suffix}");
            if file == "box" {
                assert!(error < 1e-9, "{error}");
                assert_eq!(d["corners"], 8);
                let mean = mesh
                    .triangles
                    .iter()
                    .flat_map(|t| (0..3).map(move |k| (t[k], t[(k + 1) % 3])))
                    .map(|(a, b)| {
                        let (p, q) = (mesh.points[a], mesh.points[b]);
                        (0..3).map(|i| (p[i] - q[i]).powi(2)).sum::<f64>().sqrt()
                    })
                    .sum::<f64>()
                    / (3 * mesh.triangles.len()) as f64;
                assert!((0.8..1.3).contains(&mean), "mean edge {mean}");
            }
        }
    }
}

#[test]
fn surface_options_are_checked_before_reading() {
    let missing = Path::new("missing.step");
    for options in [
        SurfaceOptions::new(0.),
        SurfaceOptions {
            tolerance: Some(-1.),
            ..SurfaceOptions::new(1.)
        },
        SurfaceOptions {
            min_size: Some(2.),
            ..SurfaceOptions::new(1.)
        },
        SurfaceOptions {
            feature_angle: 180.,
            ..SurfaceOptions::new(1.)
        },
    ] {
        let error = generate_surface(missing, &options).unwrap_err();
        assert!(!error.contains("CAD I/O"), "{error}");
    }
    let budget = SurfaceOptions {
        max_triangles: 10,
        ..SurfaceOptions::new(1.)
    };
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks/cad/fixtures");
    let error = generate_surface(&fixtures.join("box.step"), &budget).unwrap_err();
    assert!(error.starts_with("meshing failed: ") && error.contains("max_triangles"));
}

#[test]
fn revolution_preserves_every_meridian_pair() {
    let corpus = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks/cad/corpus");
    for (name, faces) in [("tilted-torus", 1), ("oblique-stepped-sleeve", 7)] {
        let path = corpus.join(format!("{name}.step"));
        let mesh = generate_surface(&path, &SurfaceOptions::new(1.)).unwrap();
        assert_eq!(mesh.diagnostics["seed_method"], "revolution");
        assert_eq!(mesh.diagnostics["faces"], faces);
        assert!(mesh.diagnostics["volume"].as_f64().unwrap() > 0.);
    }
}
