# CUDA Fourier sampling for Meshers

This experimental Rust adapter evaluates batches of a periodic scalar field on an NVIDIA GPU. It uses a small CUDA C++ kernel and Rust's existing `ScalarField` interface. The CPU core and Python wheels have no CUDA build or runtime dependency.

Each mode stores three wave-vector components, a phase and an amplitude. For example, a single x wave with amplitude 0.4 has value 0.4 at x = 0.25 and zero at x = 0.5.

```rust
use meshers_cuda::{CudaFourier, Fourier};
use meshers_core::implicit::{generate, Options, ScalarField};
use std::f64::consts::TAU;

let field = Fourier::new(vec![[TAU, 0., 0., 0., 0.4]])?;
let gpu = CudaFourier::new(field)?;
let values = gpu.sample(&[[0.25, 0., 0.], [0.5, 0., 0.]])?;
assert!((values[0] - 0.4).abs() < 1e-12 && values[1].abs() < 1e-12);
```

For automatic CPU meshing, pass a `meshers_core::fourier::Fourier` directly to `generate`. Only construct `CudaFourier` when you explicitly want device evaluation. The adapter keeps large batches intact when CPU workers are enabled.

Pass a field as `generate(&gpu, options)` to mesh it. Scalar probes and gradients run on the CPU. The adapter keeps the coefficients and scratch buffers on the current GPU. It transfers each batch of positions and returns double-precision values. The mesher handles connectivity, constraints, orientation and quality on the CPU. The two math libraries may round differently near zero. Compare topology and geometry before relying on a new field.

## Build and replay

Install an NVIDIA CUDA toolkit with nvcc and a compatible host C++ compiler. Build on a machine with a visible GPU or set `MESHERS_CUDA_ARCH` to an nvcc architecture such as `sm_86`. The default is `native`. Run these commands from the repository root in an environment configured for CUDA.

```sh
cargo test --release --locked --manifest-path crates/meshers-cuda/Cargo.toml
cargo run --release --locked --manifest-path crates/meshers-cuda/Cargo.toml --example fourier_bench -- 96
```

The example accepts the number of modes, optional grid width and optional CPU worker count. Grid width defaults to 16. Mesh generation defaults to automatic CPU selection. The standalone sample timing compares one CPU thread with the device. Use 6 for the unperturbed gyroid and 96 or 192 for the seeded perturbations. The benchmark checks identical cells, surface triangles, tags and periodic pairs, then compares coordinates, signed volume and minimum shape quality.

[Measured sampling time, full generation time and numerical checks](../../benchmarks/cuda-fourier.md)
