# GPU sampling and total mesh generation

## Integrated comparison on 0.4.1

20 December 2026. Meshers 0.4.1 (core `eb3930c3`), Rust 1.99.1 release, Windows 11 Pro x86-64 build 26200, Core Ultra 9 285K, 24 logical processors, 63.4 GiB usable RAM, RTX 5090 with driver 621.40. Automatic selection chose 24 workers. Each entry gives the median and range in milliseconds for five alternating CPU and GPU pairs after one warm-up pair. Setup is a separate single observation. Peak memory was not measured in this run. CUDA Toolkit 13.5 targeted the local GPU. Replay the release example below with arguments `6 16`, `96 24` and `192 24`. Omit the worker argument. The field, seed and band follow the original experiment.

| Modes | Grid | Full CPU mesh | Full hybrid mesh | CUDA setup |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 16³ | 90 (86–92) | 84 (84–85) | 98 |
| 96 | 24³ | 839 (628–899) | 814 (573–845) | 93 |
| 192 | 24³ | 1567 (1493–1611) | 1558 (1398–2077) | 130 |

Keep the automatic CPU path for one mesh. Setup exceeded the median warm saving in every case. The larger cases varied enough that these runs cannot establish a repeatable end-to-end speedup. The adapter lets callers reuse device buffers across many FP64 batches.

| Modes | Nodes | Tet4 | Signed volume | Min / p01 MMG | Sampled wall / coverage error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 6237 | 19465 | 0.2258867686 | .062295 / .191143 | .0024345 / .0017112 |
| 96 | 15911 | 56754 | 0.2257022973 | .038894 / .226262 | .0012184 / .0010166 |
| 192 | 16054 | 57230 | 0.2261964650 | .043246 / .226003 | .0013493 / .0010585 |

Both paths returned identical Tet4 and surface connectivity, boundary tags and periodic pairs. All warm-up cells had positive orientation. Across all pairs, the largest coordinate difference was below 3.34e-16 and the largest FP64 field difference on the 65,536 samples was below 6.67e-16. These checks cover mesh generation only.

## Original single-thread comparison

11 December 2026. Intel Core i7-12700H, 20 logical processors, 31.7 GiB physical RAM, Windows 11 Pro x86-64 build 26300, Rust 1.99.1, release profile. NVIDIA GeForce RTX 3070 Ti Laptop GPU, 8 GiB, driver 591.44, CUDA Toolkit 13.4. Built for the local GPU using nvcc. The CPU core is unchanged from `04b23328`. Adapter and benchmark at `acb43674`.

```sh
cargo test --release --locked --manifest-path crates/meshers-cuda/Cargo.toml
cargo run --release --locked --manifest-path crates/meshers-cuda/Cargo.toml --example fourier_bench -- 6
cargo run --release --locked --manifest-path crates/meshers-cuda/Cargo.toml --example fourier_bench -- 96
cargo run --release --locked --manifest-path crates/meshers-cuda/Cargo.toml --example fourier_bench -- 192
```

These commands originally used one thread. The current example uses automatic CPU selection for mesh generation. Append `16 1` after the mode count to pin the original grid and worker count. The separately timed CPU sample call remains serial.

The example expands the gyroid into six sine terms. Larger cases add seeded periodic Fourier terms (seed 451). Compare the same Rust scalar field on one CPU thread and the CUDA adapter with the same CPU settings. The 192-mode case is a separate workload. One warmup pair and five alternating pairs per process. Report medians. Time 65,536 field samples separately, including transfers. Time the entire `implicit::generate` call separately from the sampling microbenchmark. Each call creates the mesh in memory. No file I/O, assembly or solve.

| Modes | Sample CPU / GPU ms | Full CPU / hybrid ms | Warm speedup | CUDA initialization ms | Process peak MiB |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 8.17 / 0.94 | 316.72 / 272.98 | 1.16Ã— | 770.43 | 124.29 |
| 96 | 165.02 / 2.74 | 2022.76 / 896.95 | 2.26Ã— | 753.18 | 123.87 |
| 192 | 357.65 / 17.20 | 3990.53 / 1804.75 | 2.21Ã— | 846.48 | 124.33 |

CUDA initialization includes context creation, allocation and coefficient upload. It exceeds the warm saving for a single six-mode mesh. Reuse the adapter across calls. Peak working set covers the host process running both paths. Device peak memory was not measured. See the multicore sweep below for a separate comparison.

## Geometry checks

The domain is the periodic unit cube, 16 cells per axis, band [-0.35, 0.35], geometry tolerance 0.03, linear tetrahedra, no optimization passes, default snap 0.2 and no minimum shape gate. Both paths use the same gradient and pointwise CPU evaluations. Only large batches use CUDA. No fallback or geometry repair was requested.

| Modes | Nodes | Tet4 | Signed volume | Min / p01 MMG | Sampled wall / coverage error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 6,237 | 19,465 | 0.2258867686 | .062295 / .191143 | .0024345 / .0017112 |
| 96 | 6,265 | 19,640 | 0.2257284019 | .042168 / .202450 | .0034573 / .0022409 |
| 192 | 6,308 | 19,788 | 0.2262130917 | .037965 / .209264 | .0030651 / .0022988 |

Both paths returned identical Tet4 and Tri3 connectivity, tags and periodic pairs. Every cell had positive orientation. Maximum absolute differences were 6.67e-16 for the field samples and 8.00e-14 per mesh coordinate. The measurements establish parity on these fixtures only. Quality remains low on some cells. They do not measure solver convergence.

## Multicore CPU and CUDA

11â€“12 December 2026. A separate Rust experiment compared the same periodic fields and geometry checks using the CUDA adapter from bc61c466 and a Rayon wrapper around the reference Fourier field. The workstation ran Windows 11 Pro x86-64 on a Core Ultra 9 285K with 24 logical processors and 63.4 GiB RAM. Its RTX 5090 had 32 GiB VRAM, driver 621.40 and CUDA Toolkit 13.5. Both machines used Rust 1.99.1 and release builds. The laptop configuration is above.

Each CPU configuration distributed batches of at least 512 samples with a minimum task size of 64. One worker used the serial path. CUDA used the same batch threshold and included transfers. Scalar probes and gradients remained on the CPU. Optimization was off. The experiment warmed the pools and device before timing and rotated the order for five rounds. The [individual measurements](cuda-threads.csv) include pool sizes, sampled geometry checks and shape scores. The 16Â³ sweep went up to 20 workers. The 24Â³ sweep also included 24. This experiment informed the integrated worker policy. The [production CPU benchmark](cpu-scaling.md) also charges for worker startup.

Median generation time in milliseconds. Each CPU entry uses the fastest tested worker count for that row. CUDA setup is a separate single observation.

| CPU and GPU | Grid | Modes | CPU workers | CPU | CUDA warm | CUDA setup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| i7 / 3070 Ti | 16Â³ | 6 | 12 | 270 | 271 | 1378 |
| i7 / 3070 Ti | 16Â³ | 96 | 20 | 994 | 1031 | 587 |
| i7 / 3070 Ti | 16Â³ | 192 | 12 | 1781 | 1873 | 219 |
| Ultra 9 / 5090 | 16Â³ | 6 | 8 | 83 | 83 | 393 |
| Ultra 9 / 5090 | 16Â³ | 96 | 20 | 283 | 266 | 125 |
| Ultra 9 / 5090 | 16Â³ | 192 | 20 | 485 | 473 | 106 |
| Ultra 9 / 5090 | 24Â³ | 96 | 24 | 607 | 591 | 124 |
| Ultra 9 / 5090 | 24Â³ | 192 | 20 | 1113 | 1066 | 113 |

On the 24Â³ grid CUDA saved 16 to 47 ms per warm mesh. Setup exceeded that saving in both cases. CPU selection avoids device initialization on a single mesh. These numbers apply to this field family and resolution range.

## Integrated worker check

12 December 2026 on the same laptop. With the new default, the 16Â³, 96-mode example selected 20 CPU workers. Five warm runs gave 833 ms for CPU generation and 789 ms with explicit CUDA sampling. CUDA setup took 184 ms. The host process peaked at 126.5 MiB. The two meshes had 6,265 nodes, 19,640 identically ordered tetrahedra, matching skin, tags and periodic pairs, and maximum coordinate difference below 2.5e-16. This run includes CPU worker startup and uses a different build from the earlier sweep. The small warm advantage changed direction across experiments. Keep the CPU default and measure the actual workload before opting into CUDA.
