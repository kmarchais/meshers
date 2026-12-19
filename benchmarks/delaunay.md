# Delaunay conflict search

For the periodic solver case, see [parallel Delaunay and CUDA on the Schwarz P solver mesh](schwarz-delaunay/README.md).

11 December 2026. Intel Core i7-12700H, 20 logical processors, 31.7 GiB physical RAM, Windows 11 Pro x86-64 build 26300, Rust 1.99.1, release profile.

```sh
cargo run --locked --release --example delaunay_bench
```

Run at `d0aa4ece` and `1d7ee341`. Each inserts the eight unit cube corners followed by seeded uniform points. One warmup pair and five alternating serial and four-worker pairs per case. Medians include building the pool, insertion, hull and output. The revision changes parallel dispatch from 512 to 2,048 cells and defers pool construction until needed.

| Points | Seed | Tet4 | Old 4 workers ms | New serial ms | New 4 workers ms | MMG min / p01 | Min angle ° |
| ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| 160 | 7981 | 959 | 6.26 | 4.10 | 3.97 | 0.001753 / 0.008137 | 0.09564 |
| 640 | 7981 | 4,075 | 40.31 | 36.81 | 38.52 | 0.000293 / 0.004989 | 0.01637 |
| 1,600 | 3179 | 10,467 | 149.20 | 202.18 | 151.19 | 0.000120 / 0.006901 | 0.00672 |

The 160-point case stays serial in both new runs. Parallel work still costs more at 640 points. On the separate 1,600-point seed, four workers saved 25% against serial. Raising the threshold cost 1.99 ms relative to the original parallel run. Process peak working set was 8.06 and 8.24 MiB respectively.

Each pair produced identical tetrahedra and hull triangles. All cases retained unit signed volume within 1e-10, positive orientation and twelve hull triangles. The small angles show why these raw point sets need quality improvement before FEA. The regression suite checks every circumsphere against every vertex on a smaller input. Run `cargo test --locked --lib delaunay::`.

## Local cavity construction on 18 December 2026

The scan in `1b1afae3` evaluated 8,224,464 finite-cell in-sphere tests for the 1,600-point cube. Only 28,821 found a conflict. Those counts come from a separate instrumented run before the branch was split. To replay the comparison, use the scan and local search in `58b69e97`. The `meshers_core::delaunay::generate_parallel(&points, workers, max_tets)` walks through adjacent cells to find a conflict and visits its neighbours to discover the cavity. One worker builds each cavity in turn. Multiple workers plan replacements against a shared snapshot. The caller applies them in input order and rebuilds any proposal whose cells or outside neighbours have been replaced.

At 4,096 uniform points the local search took 44.93 ms on one worker, down from 1,075.38 ms for the one-worker scan. Four workers reduced the local time to 31.36 ms. With sites near Schwarz P, four workers saved 21% over one local worker. On the three smaller clouds one local worker had the lowest median. The 1,600-point measurements varied widely, including a 6.34 s scan. These samples do not establish a dispatch threshold.

Times in milliseconds show the median and full range. The process peaked at 15.37 MiB working set across all cases and methods.

| Sites | Count | Seed | Tet4 | Scan 1 | Scan 4 | Local 1 | Local 4 | MMG min / p01 | Min angle ° |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Uniform | 160 | 7981 | 959 | 1.80 (1.72–1.98) | 1.79 (1.74–1.96) | 0.86 (0.84–0.91) | 1.50 (1.36–1.52) | 0.001753 / 0.008137 | 0.09564 |
| Uniform | 640 | 7981 | 4075 | 23.44 (23.35–70.02) | 24.01 (22.60–29.97) | 3.88 (3.87–3.96) | 4.70 (4.56–4.89) | 0.000293 / 0.004989 | 0.01637 |
| Uniform | 1600 | 3179 | 10467 | 169.87 (143.57–6335.05) | 193.61 (119.82–779.53) | 14.62 (11.34–30.29) | 15.40 (11.48–32.87) | 0.000120 / 0.006901 | 0.00672 |
| Uniform | 4096 | 5719 | 27114 | 1075.38 (1057.26–1151.23) | 800.45 (763.33–851.19) | 44.93 (42.65–47.95) | 31.36 (30.46–37.29) | 0.000056 / 0.006208 | 0.00325 |
| Schwarz P | 4096 | 5719 | 25743 | 1042.48 (987.76–1062.50) | 733.74 (688.66–763.65) | 35.89 (35.09–40.95) | 28.36 (26.32–30.96) | 0.000042 / 0.004929 | 0.00230 |

### Replay and checks

Run the release example above. Each row uses the same eight cube corners, then the seeded generator in [the example](../crates/meshers-core/examples/delaunay_bench.rs). The Schwarz P row accepts interior points only where `abs(cos(2πx) + cos(2πy) + cos(2πz)) ≤ 0.1`. This tests point placement near the sheet. The filled domain remains the unit cube. Periodic pairing, trimming, adaptation and FE solves are outside this timing.

The example alternates scan with one and four workers and local construction with one and four workers, reversing the sequence each round. Each method gets one warm-up and five timed calls. Times include validation, worker startup, insertion and output, with a peak budget of 12 tetrahedra per input point. The scan starts workers only from 2,048 live tetrahedra. Checks and point generation run outside the timer.

All calls returned identical ordered cells and hull triangles for each input. Every tetrahedron had positive signed volume, the sum was within 1e-10 of one and the hull had twelve triangles. The small minimum angles warrant quality improvement before a stress calculation. The smaller regression cases check every vertex against every circumsphere.

Intel Core Ultra 9 285K, 24 logical CPUs, 68,062,457,856 bytes physical RAM, Windows 11 Pro x86-64 build 26200. Rust 1.99.1, release with thin LTO, double precision.
