# Curved Tet10 at matched notch fidelity

Both curved routes passed on the original and rotated notch in STEP and IGES at 4 mm bulk spacing. The largest sampled distance across 72 solves was 0.00342 mm against a 0.015 mm limit. The largest relative energy error was 4.25% against a 10% limit. All six settings per file passed three times. The affine Gmsh study needed both 0.005 mm rim sag and a 0.3 mm local wall target to pass on these files. Its other attempts remain in the [affine snapshot](2026-12-01-notch-fidelity.json).

The load uses global x measured from each CAD solid's centroid. All exterior nodes receive the manufactured displacement (0.0001x³, 0, 0) mm. The body force is (−0.0018x, 0, 0) with consistent mm and MPa units. Isotropic elasticity uses E = 2.5 MPa and ν = 0.25. The global load axis stays fixed when the solid rotates. Each fresh worker reads the pinned exchange file directly. Gmsh 4.15.2 uses seed 1 and Delaunay tetrahedra with curved second-order elevation. Meshers uses its public order-2 prism generator. Each route keeps the generated midside coordinates.

Assembly integrates the curved Jacobian and physical gradients at 125 collapsed Gauss points. Diagonally preconditioned CG uses relative tolerance 1e-10 and absolute tolerance 1e-12. The numerator is the energy norm of the gradient error on the returned mesh, evaluated at 343 points and checked against 125. The denominator integrates 27 × 10⁻⁸ x⁴ independently over the 12 × 8 × 4 mm box minus its radius-1.5 mm semicylinder, with 16-point Gauss rules per Cartesian or polar coordinate and the fixture rotation. The affine snapshot normalized by an exact moment on each affine mesh.

The audit checks conformity and midside connectivity, reads Tri6 connectivity and all eight face tags through VTKHDF, and verifies positive Jacobians throughout each cell with cubic Bernstein bounds. In fixture coordinates it samples each mapped Tri6 against its own trimmed face and measures CAD witnesses against subdivisions of the same labelled skin. Witnesses include the cap rims and the split front walls. Subdivision doubles from 4 until successive forward and reverse maxima differ by less than 0.00025 mm on every face, with at least 16 subdivisions. These are sampled distances.

## Fastest accepted setting by median worker wall time

Each row uses three fresh workers. Sag and local face size are in mm. A dash means default sizing. Wall time includes startup, geometry audit, stiffness and load assembly, solve, and energy evaluation. The curved runs use denser quadrature and a different geometry audit, so end-to-end times include those protocol costs. RSS is median peak worker memory. [All curved runs, timings, Jacobians, distances and configuration](2026-12-01-notch-curved.json)

| File | Mapping / route | Sag / face | Cells | Nodes | Free DOFs | Energy error | Generate ms | Assemble ms | Solve ms | Wall s | RSS MiB |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| notch.step | affine gmsh | 0.005 / 0.3 | 4103 | 7139 | 11655 | 0.59% | 102.9 | 213.7 | 85.3 | 1.98 | 511 |
| notch.step | affine prism | — / — | 264 | 597 | 465 | 2.52% | 9.2 | 16.8 | 3.3 | 1.09 | 449 |
| notch.step | curved gmsh | — / — | 139 | 309 | 261 | 3.28% | 17.2 | 33.6 | 2.2 | 1.31 | 479 |
| notch.step | curved prism | 0.025 / — | 189 | 438 | 324 | 3.42% | 9.0 | 46.8 | 3.0 | 1.16 | 457 |
| notch.iges | affine gmsh | 0.005 / 0.3 | 4108 | 7141 | 11673 | 0.60% | 100.2 | 205.6 | 84.4 | 1.92 | 509 |
| notch.iges | affine prism | — / — | 264 | 597 | 465 | 2.52% | 9.2 | 18.7 | 3.7 | 1.10 | 448 |
| notch.iges | curved gmsh | — / — | 139 | 309 | 261 | 3.28% | 14.1 | 33.3 | 2.3 | 1.31 | 476 |
| notch.iges | curved prism | 0.025 / — | 189 | 438 | 324 | 3.42% | 8.1 | 42.9 | 2.8 | 1.16 | 456 |
| rotated-notch.step | affine gmsh | 0.005 / 0.3 | 2604 | 4779 | 6867 | 1.53% | 77.3 | 128.3 | 39.8 | 1.61 | 500 |
| rotated-notch.step | affine prism | — / — | 270 | 609 | 477 | 3.69% | 9.3 | 17.1 | 3.5 | 1.13 | 449 |
| rotated-notch.step | curved gmsh | — / — | 138 | 308 | 258 | 3.91% | 15.7 | 33.0 | 2.3 | 1.30 | 478 |
| rotated-notch.step | curved prism | 0.025 / — | 189 | 438 | 324 | 3.99% | 9.0 | 42.8 | 2.8 | 1.17 | 456 |
| rotated-notch.iges | affine gmsh | 0.005 / 0.3 | 2652 | 4835 | 7059 | 1.59% | 76.4 | 132.4 | 42.1 | 1.64 | 497 |
| rotated-notch.iges | affine prism | — / — | 264 | 597 | 465 | 3.60% | 8.3 | 17.1 | 3.5 | 1.09 | 448 |
| rotated-notch.iges | curved gmsh | — / — | 136 | 306 | 252 | 4.25% | 14.1 | 32.2 | 2.2 | 1.31 | 476 |
| rotated-notch.iges | curved prism | 0.025 / — | 189 | 438 | 324 | 3.99% | 8.2 | 42.4 | 2.7 | 1.15 | 456 |

The measurements used one numerical thread on the Ryzen 7 7730U. The other four fleet configurations are pending because this host has no outgoing submission route. The installed binding hashes match the affine snapshot.

Replay with the CAD benchmark environment, repository root, solver directory, binding test helpers and progress helper on PYTHONPATH. Submit through the shared queue.

```sh
qrun -l "Compare curved notch meshes" --progress report --interrupt restart --check-start 6 -- python demos/solver/cad_notch_curved.py benchmarks/cad/partition/2026-12-01-notch-curved.json
```
