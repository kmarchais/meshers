# Meshers 0.4.1 release checks

The [release suite](../../docs/site/benchmark-history.md) compares 0.4.1 (`3bbcf5d2`) with 0.4.0 (`955b6863`). Each configuration ran one warmup pair and five alternating measured pairs per fixture with one numerical thread. The three systems below used the packaged wheels. All 11 fixtures passed on each system.

## Schwarz P verification

Both versions produced the same solver mesh on each host and a worst relative strain-energy discrepancy of 0.7077% against the [reference tensor](../../demos/solver/release-wheel/schwarz-reference.json). The limit was 1%.

| System | 0.4.0 | 0.4.1 |
| --- | --- | --- |
| Windows Core Ultra 9 285K | [Record](windows-ultra9-285k-0.4.0.json) | [Record](windows-ultra9-285k-0.4.1.json) |
| Windows Core i7-12700H | [Record](windows-i7-12700h-0.4.0.json) | [Record](windows-i7-12700h-0.4.1.json) |
| Linux Ryzen 7 7730U | [Record](linux-ryzen7-7730u-0.4.0.json) | [Record](linux-ryzen7-7730u-0.4.1.json) |

Run the [candidate wheel check](../../docs/site/performance.md#candidate-wheel-fea-gate) once per version. It reads the exported 24-cell periodic mesh back from VTKHDF. Each mesh had 42,320 nodes, 189,873 positively oriented Tet4 cells, a solid volume of 0.500000005 and a minimum MMG quality of 0.3849. Opposite faces matched on all three axes.

The float64 geometry audit sampled 235,592 triangle vertices, edge midpoints and centroids, counting repeats. The maximum distance bound toward the analytic surface was 0.000388 rounded up. In reverse, the maximum distance was below 0.000240 for 17,706 samples generated from a scrambled 2D Sobol net of 2,048 points (seed 119) using wall roots and cap probes. The limit in both directions was 0.002.

The isotropic material has Young’s modulus 2.5 and Poisson’s ratio 0.25. For each version the solver ran six prescribed-strain and six stress-controlled load cases with periodic boundary conditions. The Jacobi-preconditioned conjugate gradient solver used relative tolerance 1e-12, absolute tolerance 1e-14 and a 20,000-iteration limit. The records include the free degrees of freedom, assembly time and per-load residuals. Each solver check ran once.

The Core i7 laptop ran on mains power with the Balanced plan. The G3 was unreachable over SSH and the MacBook had no configured SSH route from the workstation.
