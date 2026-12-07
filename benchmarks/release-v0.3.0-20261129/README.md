# Meshers 0.3.0 release measurements

The release commit is `8593c60e99eb933166fbeaaccad8d9299746e20c`. The paired fixtures compare 0.3.0 with 0.2.1 using one numerical thread and five measured pairs after one warmup pair per fixture. Each record includes the driver and native binary hashes, CPU, memory, OS and package versions.

The Schwarz P check measures worst relative strain-energy discrepancy against the frozen stiffness tensor. It checks the exported Tet4 mesh at 24 background cells, then runs six prescribed-strain and six stress-controlled solves. Its acceptance limit is 1%. The solid uses isotropic linear elasticity with Young's modulus 2.5 and Poisson's ratio 0.25 under periodic boundary conditions. The JSON records include the geometry audit, solver residuals and timings.

| Configuration | Paired fixtures | Schwarz P energy discrepancy |
| --- | --- | --- |
| Windows Core i7-12700H | [PASS, 11 fixtures](windows-i7-12700h-paired.json) | [0.7077%](windows-i7-12700h-schwarz.json) |
| Windows Core Ultra 9 285K | [PASS, 11 fixtures](windows-ultra-9-285k-paired.json) | [0.7077%](windows-ultra-9-285k-schwarz.json) |
| GitHub Ubuntu x86-64 | See hosted release suite | [0.7077%](ci-ubuntu-schwarz.json) |
| GitHub macOS ARM64 | n/a | [0.7076%](ci-macos-schwarz.json) |
| GitHub Windows x86-64 | n/a | [0.7077%](ci-windows-schwarz.json) |

The Core i7-12700H ran on mains power with the Balanced plan. The Ryzen 7 7730U was unreachable over SSH. The Core i7-10750H and Apple M4 fleet machines were offline during the release run.

[Hosted release benchmark history](../../docs/site/benchmark-history.md) · [Schwarz P settings and reference](../../docs/site/performance.md#candidate-wheel-fea-gate)
