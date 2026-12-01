# Curved notch Tet10 stiffness assembly, 2026-12-01

On the Ryzen 7 7730U, the mixed rule saved 3.5–6.1 ms in median notch stiffness assembly. The complete workers took 1.14–1.31 s. One Gmsh case took longer with the mixed rule. The default continues to integrate every cell with the caller's rule.

The fixed settings come from the [matched curved notch study](2026-12-01-notch-curved.md). The native prism used 4 mm bulk size and 0.025 mm sag. Gmsh used 4 mm bulk size and curved second-order nodes. Both solved the same cubic manufactured displacement problem with the same mapped body load, prescribed displacements and independent energy reference. Maximum sampled boundary distances were 0.000066 mm for the prism and 0.00342 mm for Gmsh under the 0.015 mm limit. Relative energy errors were 3.42% and 3.28% respectively.

Each verification worker assembled both matrices on the same coordinates and connectivity. FastTwoSum checked that the sum of each pair of corner coordinates was exact and equal to twice its stored midside coordinate on all six edges. Certified cells used the corner Jacobian and a symmetric degree-two four-point rule for stiffness. All cells retained the Bernstein determinant audit, independent volume integration and original sampled Jacobian diagnostics. Curved notch stiffness and body loads used 125 quadrature points. The energy-error check used 343 points.

| Input | Certified / cells | Stiffness ms, baseline / mixed | Complete s, baseline / mixed |
| --- | ---: | ---: | ---: |
| STEP prism | 45 / 189 | 33.2 / 27.1 | 1.170 / 1.160 |
| STEP Gmsh | 51 / 139 | 25.0 / 20.1 | 1.308 / 1.293 |
| IGES prism | 45 / 189 | 34.6 / 29.2 | 1.160 / 1.137 |
| IGES Gmsh | 51 / 139 | 25.0 / 21.5 | 1.297 / 1.306 |
| STEP annular tube | 0 / 288 | 19.6 / 18.9 | 0.984 / 0.958 |

Times are medians of three fresh unprofiled workers per mode, alternating execution order across repeats. Complete time includes process startup, import, generation, audits, solve and field evaluation. Profiles in the five separate verification rows include only baseline stiffness assembly. On the STEP prism, NumPy tensor contractions took 8.2 ms of self time and matrix inversion took 6.4 ms. Array operations in the stiffness routine itself accounted for another 10.7 ms. The tube timings show variability even when every cell follows the curved route.

All 35 workers met their fixture targets. Per-input coordinate and connectivity hashes matched across workers. Relative Frobenius matrix differences stayed below 4.6e-16, with identical Jacobian statistics. Relative changes in notch strain energy and body-force work stayed below 7e-15, and free residual norms stayed below 1e-10. The independent 2 mm annular tube holdout reproduced its pressure-work and cavity expansion results using the original 14-point rule. The first queue launch failed during Gmsh import because the GLU library directory was missing from the loader path. The table uses the subsequent run with the CAD environment restored. Other machine configurations remain pending because this host has no configured submission route.

Replay in the curved notch study environment with one BLAS and OpenMP thread.

```sh
qrun -l "Compare curved Tet10 stiffness" --progress report --interrupt restart --check-start 6 -- python demos/solver/cad_notch_assembly.py benchmarks/cad/partition/2026-12-01-notch-assembly.json
```

[Worker records, profiles, peak memory and configuration](2026-12-01-notch-assembly.json)
