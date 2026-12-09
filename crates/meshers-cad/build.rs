// Copyright (c) 2026 Kevin Marchais

use std::{
    env,
    path::{Path, PathBuf},
};

const TOOLKITS: &[&str] = &[
    "TKDESTEP",
    "TKDEIGES",
    "TKXSBase",
    "TKBO",
    "TKMesh",
    "TKShHealing",
    "TKTopAlgo",
    "TKGeomAlgo",
    "TKBRep",
    "TKGeomBase",
    "TKG3d",
    "TKG2d",
    "TKMath",
    "TKernel",
];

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
        "Open CASCADE 7.9+ / 8.0.x headers missing from {}. Set OCCT_ROOT or OCCT_INCLUDE_DIR and OCCT_LIB_DIR (see meshers-cad/README.md).",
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
    for source in ["cad", "prism", "revolution", "planar", "surface"] {
        build.file(format!("native/{source}.cpp"));
    }
    let lib = setting("OCCT_LIB_DIR").or_else(|| root.map(|dir| dir.join("lib")));
    if cfg!(feature = "wheel-bridge") {
        build_wheel_bridge(&mut build, lib.as_deref());
        return;
    }

    build.compile("meshers_cad_native");
    if let Some(lib) = lib {
        println!("cargo:rustc-link-search=native={}", lib.display());
    }
    for toolkit in TOOLKITS {
        println!("cargo:rustc-link-lib=dylib={toolkit}");
    }
}

fn build_wheel_bridge(build: &mut cc::Build, lib: Option<&Path>) {
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let os = env::var("CARGO_CFG_TARGET_OS").unwrap();
    let extension = match os.as_str() {
        "windows" => "dll",
        "macos" => "dylib",
        _ => "so",
    };
    let filename = format!("meshers_cad_bridge.{extension}");
    build.define("MESHERS_CAD_SHARED", None);
    let compiler = build.get_compiler();
    let mut link = compiler.to_command();
    link.args(build.compile_intermediates());
    if compiler.is_like_msvc() {
        link.arg("/LD")
            .arg(format!("/Fe{}", out.join(&filename).display()))
            .arg("/link")
            .arg(format!(
                "/IMPLIB:{}",
                out.join("meshers_cad_bridge.lib").display()
            ));
        if let Some(lib) = lib {
            link.arg(format!("/LIBPATH:{}", lib.display()));
        }
        link.args(TOOLKITS.iter().map(|name| format!("{name}.lib")));
    } else {
        if os == "macos" {
            link.args(["-dynamiclib", "-Wl,-headerpad_max_install_names"])
                .arg(format!("-Wl,-install_name,@rpath/{filename}"));
        } else {
            link.arg("-shared");
        }
        link.arg("-o").arg(out.join(filename));
        if let Some(lib) = lib {
            link.arg("-L").arg(lib);
        }
        link.args(TOOLKITS.iter().map(|name| format!("-l{name}")));
    }
    let status = link.status().expect("could not run the C++ linker");
    assert!(
        status.success(),
        "linking the CAD wheel bridge failed: {status}"
    );
}
