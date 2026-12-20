use meshers_core::implicit::{Options, generate};

#[test]
fn same_side_edges_retain_both_walls_after_snapping() {
    // All coarse lattice nodes miss the slot. Clipping also hides the slope
    // of the field at those nodes without changing the solid.
    for (cells, clipped, film) in [
        (8, false, false),
        (8, true, false),
        (8, true, true),
        (32, false, false),
    ] {
        let field = |[x, _, _]: [f64; 3]| {
            let v = 0.006 - (x - 0.14).abs();
            let v = if clipped { v.max(-0.005) } else { v };
            if film { -v } else { v }
        };
        let output = generate(
            &field,
            Options {
                cells: [cells; 3],
                threads: 1,
                geometry_tolerance: 0.001,
                optimize_passes: 0,
                ..Options::default()
            },
        )
        .unwrap();
        let d = output.diagnostics;
        assert!(d.refined_lattice_edges > 0);
        let expected = if film { 0.012 } else { 0.988 };
        assert!(
            (d.volume - expected).abs() < 1e-9,
            "{cells} {clipped} {film}: {d:?}"
        );
        for tet in output.mesh.tets {
            let xs = tet.map(|i| output.mesh.points[i][0]);
            if film {
                assert!(xs.iter().all(|x| (x - 0.14).abs() <= 0.006 + 1e-10));
            } else {
                assert!(
                    xs.iter().all(|&x| x <= 0.134 + 1e-10)
                        || xs.iter().all(|&x| x >= 0.146 - 1e-10)
                );
            }
        }
    }
}
