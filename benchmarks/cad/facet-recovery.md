# Native boundary recovery

12 December 2026. Intel Core i7-12700H, 20 logical processors, 31.7 GiB physical RAM, Windows 11 Pro x86-64 build 26300, Rust 1.99.1, release profile. OCCT 8.0.2. Run with the OCCT SDK configured.

```sh
cargo run --release --locked -p meshers-cad --example facet_bench
cargo test --locked -p meshers-cad --lib --test grids
```

The faceted implementation at `c6bf354b` ran alongside the independent cavity changes at `16beb783`. Neither route calls cavity repair. Compare the native polyhedral method with the faceted request at 2 mm on Tet4. Clipping sets background spacing. Recovery limits final edge lengths. Each time is the file-to-mesh median after one warmup pair and five alternating pairs, including import and validation. The process peaked at 27.3 MiB.

| Fixture | Time (ms) | Nodes | Tet4 | Minimum MMG | MMG p01 | Min angle (°) | Missing facets / splits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Box STEP | 15.03 → 7.75 | 320 → 661 | 1,080 → 2,824 | .457 → .322 | .457 → .366 | 26.57 → 27.76 | 12 / 6 |
| Frustum STEP | 26.58 → 6.86 | 230 → 186 | 561 → 621 | .150 → .371 | .159 → .382 | 6.91 → 26.39 | 0 / 0 |
| Frustum IGES | 23.02 → 7.50 | 233 → 216 | 566 → 750 | .150 → .348 | .160 → .367 | 8.07 → 22.26 | 2 / 1, fan |
| Tetrahedron STEP | 5.23 → 3.19 | 60 → 95 | 120 → 256 | .320 → .403 | .320 → .403 | 19.11 → 25.24 | 0 / 0 |
| Short bevel STEP | 20.85 → 18.66 | 159 → 159 | 410 → 410 | .04554 → .04554 | .18184 → .18184 | 2.265 → 2.265 | clipped |

At `90f6113d` the bevel produced 1,170 tetrahedra with a minimum MMG of .00111 and a minimum angle of .051°. Its short constrained edge now triggers clipping before recovery. Both calls used the same algorithm, so the timing difference on this row reflects run variation. The regression test compares points, connectivity, face tags and masks for Tet4 and Tet10.

The box still uses more cells and has a lower minimum MMG than clipping. The IGES frustum used the convex fan. Signed volumes passed the 1e-7 relative CAD check. The faceted method remains opt-in. This comparison does not measure solver accuracy.
