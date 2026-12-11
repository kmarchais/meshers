# GPU sampling and total mesh generation

11 December 2026. Intel Core i7-12700H, 20 logical processors, 31.7 GiB physical RAM, Windows 11 Pro x86-64 build 26300, Rust 1.99.1, release profile. NVIDIA GeForce RTX 3070 Ti Laptop GPU, 8 GiB, driver 591.44, CUDA Toolkit 13.4. Built for the local GPU using nvcc. The CPU core is unchanged from `04b23328`. Adapter and benchmark at `acb43674`.

```sh
cargo test --release --locked --manifest-path crates/meshers-cuda/Cargo.toml
cargo run --release --locked --manifest-path crates/meshers-cuda/Cargo.toml --example fourier_bench -- 6
cargo run --release --locked --manifest-path crates/meshers-cuda/Cargo.toml --example fourier_bench -- 96
cargo run --release --locked --manifest-path crates/meshers-cuda/Cargo.toml --example fourier_bench -- 192
```

The example expands the gyroid into six sine terms. Larger cases add seeded periodic Fourier terms (seed 451). Compare the same Rust scalar field on one CPU thread and the CUDA adapter with the same CPU settings. The 192-mode case is a separate workload. One warmup pair and five alternating pairs per process. Report medians. Time 65,536 field samples separately, including transfers. Time the entire `implicit::generate` call separately from the sampling microbenchmark. Each call creates the mesh in memory. No file I/O, assembly or solve.

| Modes | Sample CPU / GPU ms | Full CPU / hybrid ms | Warm speedup | CUDA initialization ms | Process peak MiB |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 8.17 / 0.94 | 316.72 / 272.98 | 1.16× | 770.43 | 124.29 |
| 96 | 165.02 / 2.74 | 2022.76 / 896.95 | 2.26× | 753.18 | 123.87 |
| 192 | 357.65 / 17.20 | 3990.53 / 1804.75 | 2.21× | 846.48 | 124.33 |

CUDA initialization includes context creation, allocation and coefficient upload. It exceeds the warm saving for a single six-mode mesh. Reuse the adapter across calls. Peak working set covers the host process running both paths. Device peak memory was not measured. No comparison with an optimized multicore CPU field or RTX 5090 has been run.

## Geometry checks

The domain is the periodic unit cube, 16 cells per axis, band [-0.35, 0.35], geometry tolerance 0.03, linear tetrahedra, no optimization passes, default snap 0.2 and no minimum shape gate. Both paths use the same gradient and pointwise CPU evaluations. Only large batches use CUDA. No fallback or geometry repair was requested.

| Modes | Nodes | Tet4 | Signed volume | Min / p01 MMG | Sampled wall / coverage error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 6,237 | 19,465 | 0.2258867686 | .062295 / .191143 | .0024345 / .0017112 |
| 96 | 6,265 | 19,640 | 0.2257284019 | .042168 / .202450 | .0034573 / .0022409 |
| 192 | 6,308 | 19,788 | 0.2262130917 | .037965 / .209264 | .0030651 / .0022988 |

Both paths returned identical Tet4 and Tri3 connectivity, tags and periodic pairs. Every cell had positive orientation. Maximum absolute differences were 6.67e-16 for the field samples and 8.00e-14 per mesh coordinate. The measurements establish parity on these fixtures only. Quality remains low on some cells. They do not measure solver convergence.
