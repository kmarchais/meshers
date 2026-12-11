# Delaunay conflict search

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
