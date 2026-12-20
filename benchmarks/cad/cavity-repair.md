# Bounded Tet4 repair

12 December 2026. Intel Core i7-12700H, 20 logical processors, 31.7 GiB physical RAM, Windows 11 Pro x86-64 build 26300, Rust 1.99.1, release profile. OCCT 8.0.2. Run from the repository root with the OCCT SDK configured.

```sh
cargo run --release --locked -p meshers-cad --example cavity_bench
```

Build `4054abf3` uses the same in-memory 1.5 mm STEP seed for the unmodified and repaired meshes. The schedule allows eight edits with a gamma target of 0.35 and 128 search states per attempt. Each of two runs used one warmup and five timed serial calls. The last column gives both medians. The timer excludes loading, generation, cloning and independent checks. Peak working set across four fixtures was 24.6 MiB in each run.

| STEP fixture | Nodes | Tet4 | Minimum gamma before → after | First percentile | Count below 0.35 | Minimum angle (degrees) | Extra ms by run |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| box | 324 | 1,248 | 0.4377 → 0.4377 | 0.4444 → 0.4444 | 0 → 0 | 24.31 → 24.31 | 1.15 / 0.79 |
| plate | 556 | 2,034 | 0.2592 → 0.2617 | 0.2998 → 0.2998 | 114 → 114 | 14.17 → 14.17 | 23.62 / 12.93 |
| notch | 440 | 1,611 | 0.1838 → 0.2206 | 0.2900 → 0.3028 | 57 → 57 | 8.13 → 9.59 | 22.12 / 12.30 |
| tube | 288 | 864 | 0.4709 → 0.4709 | 0.4770 → 0.4770 | 0 → 0 | 27.79 → 27.79 | 0.82 / 0.97 |

The box and held-out tube needed no edits. The other cases used all eight. The earlier unguarded run at `ddddd336` raised plate minimum gamma to 0.2831 but reduced its first percentile to 0.2995. It added a 58th poor notch cell. The new guard preserves those two metrics at the cost of smaller gains in minimum gamma. Earlier medians were 11.94 ms on the plate and 9.21 ms on the notch. The unpaired timings vary considerably. Repair stays opt-in.

Both replays verified positive orientation, paired internal facets, unchanged oriented boundary triangles and boundary coordinates, and relative signed volume change below 1e-9. Volumes were 384.000000, 356.047543, 370.023772 and 198.773027 mm³. The unchanged skin preserves the same CAD approximation. These measurements do not establish improved FEA accuracy.
