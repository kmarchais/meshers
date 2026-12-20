fn main() {
    println!("cargo:rerun-if-env-changed=CAVITY_LIB_DIR");
    if let Some(dir) = std::env::var_os("CAVITY_LIB_DIR") {
        println!("cargo:rustc-link-search=native={}", dir.to_string_lossy());
    }
    println!("cargo:rustc-link-lib=dylib=cavities");
}
