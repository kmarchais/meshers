# CAD sweep quality on final Tet4 coordinates

The archived gprofng profile of the 0.12 mm tube annulus attributed 13 ms of its 64 ms sample to the inclusive `pow` symbol. The sample includes unresolved libm frames. It motivated measuring the two powers in the MMG quality diagnostic.

For positive determinant `d = 6 V` and sum of squared edge lengths `S`, raising the mean ratio to 3/2 gives `12 sqrt(12) (d / 2) / S / sqrt(S)`. The orientation check already computes the determinant on the final coordinates. The sweep visits the six edges in their original summation order. It divides half the determinant by the cubic denominator once. If either the denominator or the quotient falls outside the normal floating-point range, it uses the original powers. This covers overflow on large isotropic cells and preserves the rejection boundary for nearly collapsed cells.

## Paired results on the Ryzen 7 7730U

Times are medians in milliseconds. Each pair uses the same fixed mesh.

| STEP fixture and method | Tet4 | Native baseline | Native candidate | File to array baseline | File to array candidate |
| --- | ---: | ---: | ---: | ---: | ---: |
| tube annular 0.12 mm | 908,616 | 77.98 | 32.78 | 86.17 | 41.84 |
| tube annular 0.18 mm | 289,800 | 24.99 | 11.29 | 33.21 | 20.41 |
| tube revolution 0.14 mm | 1,016,550 | 94.59 | 34.01 | 105.86 | 44.52 |
| plate prism 0.16 mm | 935,175 | 89.58 | 41.58 | 101.90 | 53.86 |

Including backend imports, the 0.12 mm tube took 623.9 ms at baseline and 585.4 ms with the new metric.

All four cases returned byte-identical coordinates, cells, boundary triangles and tags. Signed volumes, independent MMG and dihedral distributions, topology and sampled boundary distances matched. The reported minimum MMG values agreed with the independent audit within a relative tolerance of 5 × 10⁻¹⁴. The 0.14 mm revolution exercises seam closure. The plate prism is the holdout.

An earlier version kept the nested edge iterator and divided twice. Its 0.12 mm annulus native median rose from 77.74 to 83.07 ms. The measurement file retains all four comparisons for that version. The final measurements cover the combined change to edge traversal and arithmetic.

The Rust regression test compares the metric with the original powers and the analytic result for a right tetrahedron over normal scales. It also checks the acceptance decision on subnormal determinants and very thin cells, and rejects inverted, flat and nonfinite sweeps.

## Reproduction

Build the baseline at `82bddf5eeb70f5fbb689d9b722d40c9bdc7c39f0` and the candidate in separate directories. In each, use `maturin build --release --locked --compatibility linux --manifest-path crates/meshers-python/Cargo.toml` and extract the wheel's extension beside the Python package sources. These measurements used Rust 1.100.0, GCC 15.3.0 and maturin 1.15.0.

Use the archived `sweep-core-study/worker.py` and `study.py` with the two checkout paths in baseline, candidate order. For the cross-build diagnostic minimum in `study.py`, use `math.isclose(rows[0]["min_mmg"], row["min_mmg"], rel_tol=5e-14)`. Run each phase on the shared queue.

```sh
qrun -l 'Sweep audit' --progress report --interrupt restart --check-start -- python study.py audit "$BASELINE" "$CANDIDATE"
qrun -l 'Sweep timings' --progress report --interrupt restart --check-start -- python study.py pairs "$BASELINE" "$CANDIDATE"
```

The worker verifies the STEP digest and loads the extension from the selected checkout. It times one public `generate_cad` call per fresh process after importing Meshers, OCP and NumPy. The native clock includes conversion through the binding. The file clock includes profile extraction and mesh construction. The separate backend-load clock begins before the imports. The harness limits BLAS, OpenMP, Rayon and VTK to one thread. All cases use the default chord tolerance, linear Tet4 cells and a ceiling of two million tetrahedra.

The audit computes tetrahedral shape and topology from all returned cells, signed volume by component, face labels, and sampled boundary distances in both directions. The timing runs omit this audit. One pair warms each case, followed by five measured pairs in alternating order. The [measurement file](sweep-metric.json) retains individual timings, peak process RSS, numerical settings, hardware, geometry and hashes of the four returned arrays.
