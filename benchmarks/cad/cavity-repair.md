# Bounded Tet4 repair

11 December 2026. Intel Core i7-12700H, 20 logical processors, 31.7 GiB physical RAM, Windows 11 Pro x86-64 build 26300, Rust 1.99.1, release profile. OCCT 8.0.2. Run from the repository root with the OCCT SDK configured.

```sh
cargo run --release --locked -p meshers-cad --example cavity_bench
```

At `ddddd336` the prism generator is unchanged from `04b23328`. Both sides use the same in-memory 1.5 mm STEP seed. Compare no repair to eight accepted edits at most, minimum gamma target 0.35 and 128 search states per attempt. One warmup, median of five serial calls. The timer excludes loading, generation, cloning and independent checks. Peak working set across all three fixtures was 24.6 MiB in a separate replay.

| STEP fixture | Nodes | Tet4 | Minimum gamma before → after | First percentile | Count below 0.35 | Minimum angle (degrees) | Extra ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| box | 324 | 1,248 | 0.4377 → 0.4377 | 0.4444 → 0.4444 | 0 → 0 | 24.31 → 24.31 | 0.70 |
| plate | 556 | 2,034 | 0.2592 → 0.2831 | 0.2998 → 0.2995 | 114 → 112 | 14.17 → 14.17 | 11.94 |
| notch | 440 | 1,611 | 0.1838 → 0.2290 | 0.2900 → 0.3028 | 57 → 58 | 8.13 → 9.71 | 9.21 |

The box needed no edits. Both other cases used eight. Improving the worst cell can increase the number under target, as the notch shows. Keep repair opt-in. The benchmark checks positive orientation, paired internal facets, unchanged oriented boundary triangles and boundary coordinates, and relative signed volume change below 1e-9. Volumes were 384.000000, 356.047543 and 370.023772 mm³. The unchanged skin preserves the same CAD approximation. These tests do not establish improved FEA accuracy.
