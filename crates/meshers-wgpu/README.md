# Experimental portable compute for Meshers

Keep automatic CPU meshing for production. This standalone Rust crate lets you measure three compute kernels on physical GPUs. Only the smoothing kernel feeds a meshing pipeline. The CPU core and Python wheels have no dependency on this crate. Opening a device requires an explicit call to `Compute::new` or `Compute::with_preference`.

- `classify` screens a Fourier band in FP32 and rechecks samples near either boundary in FP64. The caller supplies a positive guard in field units. The guard is empirical. Points outside it can still be misclassified. Use the original FP64 field for final geometry.
- `inspect` estimates mean ratio and in-sphere scores for positively oriented tetrahedra. The sign is a research measurement. Real Delaunay cavity updates still need robust predicates, including for nearly cospherical inputs.
- `generate_gyroid_with_accelerator(options, Some(&gpu))` requests under-relaxed Laplacian displacements from the GPU. It freezes the boundary and periodic groups. Meshers still projects and accepts vertex moves on the CPU. The CPU optimizer uses a different proposal algorithm. Compare quality as well as time.

## Run the experiment

From this crate, run `cargo test --locked` to validate the WGSL shader without a device. For the hardware benchmark set `MESHERS_TEST_BACKEND` to `vulkan`, `dx12` or `metal` and run the following command.

```sh
cargo test --release --locked --test hardware -- --include-ignored --nocapture
```

Set `MESHERS_TEST_LOW_POWER=1` to prefer integrated graphics. The benchmark prints the selected adapter. Metal and AMD hardware remain untested. CI compiles the crate and validates the shader on Windows, Linux and macOS. A passing build alone does not demonstrate hardware support.

## Measurements on 12 December 2026

Windows 11 Pro x86-64 build 26300, Core i7-12700H with 20 logical processors, 31.7 GiB RAM. NVIDIA RTX 3070 Ti Laptop GPU with driver 591.44 and Intel Iris Xe with driver 31.0.101.4502.

Times in milliseconds. Each pair shows CPU then GPU in the same process. The CPU used 20 workers. Each timing is the median of five calls after one warm-up. GPU calls include packing, buffer creation, transfers and readback. Setup is a single separate observation. Sampling and inspection use a prebuilt CPU pool. Full mesh times include the optimizer setup.

| Device and API | Setup | Classify CPU / GPU | Inspect CPU / GPU | Full mesh CPU / GPU |
| --- | ---: | ---: | ---: | ---: |
| RTX 3070 Ti Vulkan | 1166 | 7.24 / 3.24 | 0.42 / 4.10 | 114 / 143 |
| RTX 3070 Ti DX12 | 1351 | 6.70 / 2.92 | 0.57 / 3.24 | 123 / 142 |
| Iris Xe Vulkan | 922 | 5.73 / 3.50 | 0.36 / 2.89 | 132 / 153 |

The independent 96-mode classification fixture used 65,536 points. All signs matched FP64 after 32 CPU rechecks on NVIDIA and 25 on Intel with a guard of 0.0001. The inspection fixture compared 33,009 cells at one query point with robust in-sphere tests. No signs disagreed. Maximum absolute mean-ratio error was below 0.0000024. Neither fixture certifies accuracy for other inputs.

For the periodic 16³ gyroid at threshold 0.8 with one optimizer pass, the GPU proposal path was slower and reduced minimum mean ratio from 0.21793 to 0.18529. Volume changed from 0.525411 to 0.525117. The GPU path preserved the original surface coordinates, returned positive orientations and matched the CPU connectivity and periodicity checks. Maximum surface node residual was below 1.3e-12. These measurements do not establish boundary coverage or solver accuracy. Peak device memory was not measured.
