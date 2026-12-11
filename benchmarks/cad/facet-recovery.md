# Native boundary recovery

11 December 2026. Intel Core i7-12700H, 20 logical processors, 31.7 GiB physical RAM, Windows 11 Pro x86-64 build 26300, Rust 1.99.1, release profile. OCCT 8.0.2. Run with the OCCT SDK configured.

```sh
cargo run --release --locked -p meshers-cad --example facet_bench
cargo test --locked -p meshers-cad --lib --test grids
```

At `90f6113d`, compare the existing polyhedral generator from `eabf8b6c` with the faceted method. Each entry gives polyhedral → faceted. Both use a 2 mm request and Tet4. Polyhedral sets grid spacing, while faceted limits final edge lengths. File-to-mesh medians include import, recovery, refinement and validation after one warmup pair and five alternating pairs. Peak working set for the process was 27.1 MiB. No external mesher or manual repair was used.

| Fixture | ms | Nodes | Tet4 | Minimum MMG | MMG p01 | Min angle ° | Missing facets / splits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Box STEP | 10.75 → 6.24 | 320 → 661 | 1,080 → 2,824 | .457 → .322 | .457 → .366 | 26.57 → 27.76 | 12 / 6 |
| Frustum STEP | 15.49 → 5.02 | 230 → 186 | 561 → 621 | .150 → .371 | .159 → .382 | 6.91 → 26.39 | 0 / 0 |
| Frustum IGES | 14.98 → 4.40 | 233 → 216 | 566 → 750 | .150 → .348 | .160 → .367 | 8.07 → 22.26 | 2 / 1, fan |
| Tetrahedron STEP | 4.60 → 2.86 | 60 → 95 | 120 → 256 | .320 → .403 | .320 → .403 | 19.11 → 25.24 | 0 / 0 |
| Short bevel STEP | 12.64 → 6.52 | 159 → 297 | 410 → 1,170 | .04554 → .00111 | .18184 → .00112 | 2.265 → .051 | 10 / 7 |

The IGES frustum initially inverted under subdivision. Its near-flat seed triggered the convex fan fallback. The held-out bevel retained its 47.9996875 mm³ volume but produced very poor cells. Keep this method opt-in. The measurements do not establish an FEA speedup.

Signed volumes passed the 1e-7 relative CAD check. The box, frustum and tetrahedron matched 384, 112 and 36 mm³ within 1e-5. Tests reconstruct oriented exterior facets and check face masks and tags. They also reject open and reversed shells, require a split to recover a missing cube diagonal and subtract a sealed tetrahedral cavity.
