// Copyright (c) 2026 Kevin Marchais

use std::{env, path::PathBuf};

fn setting(name: &str) -> Option<PathBuf> {
    println!("cargo:rerun-if-env-changed={name}");
    env::var_os(name).map(PathBuf::from)
}

fn main() {
    println!("cargo:rerun-if-changed=native");
    let root = setting("OCCT_ROOT");
    let include = setting("OCCT_INCLUDE_DIR")
        .or_else(|| root.as_ref().map(|dir| dir.join("include/opencascade")))
        .unwrap_or_else(|| PathBuf::from("/usr/include/opencascade"));
    assert!(
        include
            .join("ShapeAnalysis_CanonicalRecognition.hxx")
            .is_file(),
        "Open CASCADE 7.9.x headers missing from {}. Set OCCT_ROOT or OCCT_INCLUDE_DIR and OCCT_LIB_DIR (see meshers-cad/README.md).",
        include.display()
    );
    println!(
        "cargo:rerun-if-changed={}",
        include.join("Standard_Version.hxx").display()
    );

    let mut build = cc::Build::new();
    build.cpp(true).std("c++17").include(&include);
    if env::var("CARGO_CFG_TARGET_ENV").as_deref() == Ok("msvc") {
        build.flag("/EHsc").define("NOMINMAX", None);
    }
    for source in ["cad", "prism", "revolution", "planar"] {
        build.file(format!("native/{source}.cpp"));
    }
    build.compile("meshers_cad_native");

    if let Some(lib) = setting("OCCT_LIB_DIR").or_else(|| root.map(|dir| dir.join("lib"))) {
        println!("cargo:rustc-link-search=native={}", lib.display());
    }
    for toolkit in [
        "TKDESTEP",
        "TKDEIGES",
        "TKXSBase",
        "TKBO",
        "TKShHealing",
        "TKTopAlgo",
        "TKGeomAlgo",
        "TKBRep",
        "TKGeomBase",
        "TKG3d",
        "TKG2d",
        "TKMath",
        "TKernel",
    ] {
        println!("cargo:rustc-link-lib=dylib={toolkit}");
    }
}
