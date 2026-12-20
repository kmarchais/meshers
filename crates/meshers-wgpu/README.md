# Experimental portable compute for Meshers

Keep automatic CPU meshing for production. This standalone Rust crate lets you measure two compute kernels on physical GPUs. Only the smoothing kernel feeds a meshing pipeline. The CPU core and Python wheels have no dependency on this crate. Opening a device requires an explicit call to `Compute::new` or `Compute::with_preference`.

- `classify` screens a Fourier band in FP32 and rechecks samples near either boundary in FP64. The caller supplies a positive guard in field units. The guard is empirical. Points outside it can still be misclassified. Use the original FP64 field for final geometry.
- `generate_gyroid_with_accelerator(options, Some(&gpu))` requests under-relaxed Laplacian displacements from the GPU. It freezes the boundary and periodic groups. Meshers still projects and accepts vertex moves on the CPU. The CPU optimizer uses a different proposal algorithm. Compare quality as well as time.

## Run the experiment

From this crate, run `cargo test --locked` to validate the WGSL shader without a device. For the hardware benchmark set `MESHERS_TEST_BACKEND` to `vulkan`, `dx12` or `metal` and run the following command.

```sh
cargo test --release --locked --test hardware -- --include-ignored --nocapture
```

Set `MESHERS_TEST_LOW_POWER=1` to prefer integrated graphics. The benchmark prints the selected adapter. Metal and AMD hardware remain untested. CI compiles the crate and validates the shader on Windows, Linux and macOS. A passing build alone does not demonstrate hardware support.

## Portable kernels on 0.4.1

20 December 2026. Meshers 0.4.1 (core `eb3930c3`), Rust 1.99.1 release, Windows 11 Pro x86-64 build 26200, Core Ultra 9 285K, 24 logical processors, 63.4 GiB usable RAM, RTX 5090 with driver 621.40. Automatic selection chose 24 workers. Each entry gives the median and range in milliseconds for five alternating CPU and GPU pairs after one warm-up pair. Setup is a separate single observation. Peak memory was not measured in this run. The fixtures below use the same classification guard and gyroid settings as the December 12 runs.

| API | Setup | Classify CPU | Classify GPU | Full CPU mesh | GPU proposals with CPU acceptance |
| --- | ---: | ---: | ---: | ---: | ---: |
| Vulkan | 446 | 1.22 (1.09–1.34) | 1.35 (1.28–1.58) | 42.37 (41.29–43.71) | 55.71 (53.52–56.77) |
| DX12 | 1365 | 1.14 (1.05–1.28) | 0.90 (0.67–1.26) | 47.33 (41.66–51.75) | 55.66 (49.53–58.19) |

Both backends matched all 65,536 FP64 classifications after 32 CPU rechecks each. The DX12 median improved only on this standalone screening task. The empirical guard gives no bound on errors for other fields.

Both GPU proposal runs preserved the initial surface coordinates, matched CPU connectivity and passed periodicity and positive orientation checks on 33,009 tetrahedra. Minimum mean ratio fell from 0.21793 to 0.18529 and volume changed from 0.525411 to 0.525117. The CPU optimizer produced better minimum quality in less time on this fixture. Keep it as the default.

## Earlier measurements on 12 December 2026

These runs also initialized a third kernel for tetrahedron inspection. The current experiment leaves conflict detection to the [Delaunay benchmarks](../../benchmarks/schwarz-delaunay/conflicts/README.md).

Windows 11 Pro x86-64 build 26300, Core i7-12700H with 20 logical processors, 31.7 GiB RAM. NVIDIA RTX 3070 Ti Laptop GPU with driver 591.44 and Intel Iris Xe with driver 31.0.101.4502.

Times in milliseconds. Each pair shows CPU then GPU in the same process. The CPU used 20 workers. Each timing is the median of five calls after one warm-up. GPU calls include packing, buffer creation, transfers and readback. Setup is a single separate observation. Sampling and inspection use a prebuilt CPU pool. Full mesh times include the optimizer setup.

| Device and API | Setup | Classify CPU / GPU | Full mesh CPU / GPU |
| --- | ---: | ---: | ---: |
| RTX 3070 Ti Vulkan | 2107 | 5.77 / 2.87 | 145 / 164 |
| RTX 3070 Ti DX12 | 1726 | 6.85 / 1.78 | 122 / 155 |
| Iris Xe Vulkan | 1336 | 6.00 / 3.83 | 146 / 156 |

The independent 96-mode classification fixture used 65,536 points. All signs matched FP64 after 32 CPU rechecks on NVIDIA and 25 on Intel with a guard of 0.0001. Other inputs can still produce incorrect signs.

For the periodic 16Â³ gyroid at threshold 0.8 with one optimizer pass, the GPU proposal path was slower and reduced minimum mean ratio from 0.21793 to 0.18529. Volume changed from 0.525411 to 0.525117. The GPU path preserved the original surface coordinates, returned positive orientations and matched the CPU connectivity and periodicity checks. Maximum surface node residual was below 1.3e-12. These measurements do not establish boundary coverage or solver accuracy. Peak device memory was not measured.
