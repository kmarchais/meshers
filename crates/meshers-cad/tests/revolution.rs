// Copyright (c) 2026 Kevin Marchais

use std::{fs, path::Path};

use meshers_cad::{Cells, Method, Options, generate};

#[test]
fn conflicting_original_wall_trim_keeps_both_sectors() {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../benchmarks/cad/corpus/oblique-transfer.iges");
    let iges = fs::read_to_string(&source).unwrap();
    // Move one end of an IGES type 110 line by 1e-9 inch. Sewing still
    // succeeds, but the original walls now disagree at their shared rim.
    let seam = "110,0.168658107,-3.330105882E-02,0.12916302,0.200214379,";
    assert_eq!(iges.matches(seam).count(), 1);
    let modified = iges.replace(seam, &seam.replace("0.168658107", "0.168658108"));
    let path = std::env::temp_dir().join(format!("meshers-rim-{}.iges", std::process::id()));
    fs::write(&path, modified).unwrap();

    let options = Options {
        method: Method::Revolution,
        order: 2,
        ..Options::new(0.9375)
    };
    let original = generate(&source, &options);
    let conflicting = generate(&path, &options);
    fs::remove_file(path).unwrap();

    for (result, layers, count) in [(original, 27, 1863), (conflicting, 28, 1932)] {
        let mesh = result.unwrap();
        assert_eq!(mesh.diagnostics["layers"], layers);
        assert!(mesh.diagnostics["minimum_jacobian_ratio"].as_f64().unwrap() > 0.0);
        assert!(matches!(mesh.cells, Cells::Tet10(rows) if rows.len() == count));
    }
}
