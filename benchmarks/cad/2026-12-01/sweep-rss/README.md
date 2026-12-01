# Direct coordinate assembly in Tet10 elevation

The release elevates and repairs midside nodes in the tail of the returned coordinate vector. For V vertices and E unique edges it reserves V+E triples once, alongside the E straight midpoints used by backtracking. This removes one E-triple temporary from final assembly (24E bytes of payload). On the original 599,017-edge notch that accounts for 13.7 MiB. The retained allocation trace and reverse-order timings are in results.json and timing.json. Python already reused the Rust buffers in those traces.

## Independent release comparison, 2026-12-01

Baseline 961da327 and the direct assembly change used the default release Python extension with generic edge numbering. Fixed spacing was 0.25 mm, order 2, one fresh process per build and exchange file. STEP ran baseline first and IGES ran direct first. Peak RSS covers the first complete public call before importing Gmsh. Times below are medians of the next three complete calls.

| Fixture | Cells | Peak KiB, baseline / direct | Warm ms, baseline / direct |
| --- | ---: | ---: | ---: |
| Rotated notch STEP | 251664 | 386176 / 379392 | 119.4 / 117.0 |
| Rotated notch IGES | 270504 | 389152 / 381860 | 129.7 / 128.2 |
| Tilted offset tube STEP | 96768 | 351164 / 351872 | 53.4 / 54.0 |
| Tilted offset tube IGES | 96768 | 350520 / 350524 | 58.5 / 57.4 |

Both prism cases saved memory. The annular cases missed that objective, and the STEP annulus ran slightly slower. These timings have only three warm samples. Arrays matched byte for byte within every exchange file, including coordinates, Tet10 and Tri6 connectivity, face labels and periodic-pair arrays. Exterior conformity passed. Gmsh's minimum curved determinant exceeded 0.0043 throughout and Gauss3 volume differed from analytic volume by less than 6e-8 relative. Both releases accepted each exact cell budget and rejected one fewer. These checks cover mesh generation and geometry only.

The existing stencil-only probe improved warm times on notch, plate and tube but raised first-call peak RSS on all three in the reverse-order run. It remains a separate prototype. The independent release comparison exercises direct assembly alone.

## Reproduction and availability

Build each revision with cargo build --release --locked against the meshers-python manifest. Select its extension through PYTHONPATH and run the holdout worker once per fixture in a fresh process, for example:

    python -m benchmarks.cad.coordinate_holdout benchmarks/cad/fixtures/rotated-notch.step

Use one OpenBLAS and OpenMP thread. The raw timing, geometry, and array hashes are in holdouts.json. The production Python tests for adaptive meshes, interpolation, curved fitting and volume, CAD profiles and revolution returned 106 passes and three optional surface-feature skips.

Hardware was a Ryzen 7 7730U with 16 logical CPUs, 31,715,784 KiB usable RAM, Ubuntu 26.04.1 LTS x86_64. Other configurations are pending. The OMEN link was reachable with read-only access. Lenovo, G3 and MacBook had no linked environment or configured SSH destination on the benchmark machine.
