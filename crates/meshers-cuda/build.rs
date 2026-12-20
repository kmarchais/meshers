fn main() {
    println!("cargo:rerun-if-changed=src/fourier.cu");
    println!("cargo:rerun-if-env-changed=MESHERS_CUDA_ARCH");
    let arch = std::env::var("MESHERS_CUDA_ARCH").unwrap_or_else(|_| "native".into());
    cc::Build::new()
        .cuda(true)
        .cudart("static")
        .flag(format!("-arch={arch}"))
        .flag("--fmad=false")
        .file("src/fourier.cu")
        .compile("meshers_fourier");
}
