# Curved Tet10 on two ring tori

The wheel torus has major radius 1 mm and tube radius 0.2 mm. The independent holdout uses the existing tilted-torus test geometry, with radii 3.2 and 0.7 mm, center (3, 5, −12) mm and axis (1, 2, −3). Both routes read the same STEP and IGES solids. Both IGES fixtures use the millimetre B-rep export. An initial face-only IGES export of the holdout failed native watertight-shell validation and yielded no Gmsh volume cells.

Admission required a positive whole-cell Jacobian bound, a conforming Tet10 exterior with the original face tag, two closed seam loops through midside nodes, relative volume and energy errors at most 1%, and sampled distances in each direction at most 0.002 mm. The forward distance uses 28 points per Tri6 and the analytic torus distance. The reverse check starts at 1,403 independent angular points and finds witnesses on curved triangles. This bounds the distance at those sampled points.

The manufactured displacement in local torus coordinates is (0.001 |x|², 0, 0) mm. All wall nodes have prescribed displacement. The body force is (−0.01, 0, 0) with isotropic Lamé parameters λ = μ = 1. The isoparametric elasticity solver uses 14-point stiffness and load quadrature, diagonal-preconditioned CG, and a separate 64-point quadrature for the energy error on the meshed domain. The denominator comes from the exact torus moments. Signed volume uses an independent cubic-exact rule. Each format and route ran in a fresh single-threaded worker.

## Fastest admitted setting tested

Each time is one observation on the Ryzen 7 7730U. Generation includes CAD import, assembly includes the Jacobian audit, and solve includes boundary elimination. The total adds these three stages. Peak RSS includes the worker and separate geometry audit.

| Geometry | Route | Tet10 | Free DOFs | Energy error | Gen / assembly / solve (ms) | Total (ms) | Peak MiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| step_header_data.stp | revolution | 2,046 | 6,138 | 0.240% | 7 / 132 / 36 | 175 | 451 |
| step_header_data.stp | gmsh | 4,328 | 11,808 | 0.212% | 125 / 287 / 71 | 483 | 462 |
| torus.iges | revolution | 1,860 | 5,394 | 0.237% | 7 / 123 / 30 | 161 | 445 |
| torus.iges | gmsh | 4,281 | 11,646 | 0.217% | 123 / 298 / 85 | 507 | 460 |
| tilted-torus.step | revolution | 2,046 | 6,138 | 0.257% | 8 / 133 / 34 | 176 | 452 |
| tilted-torus.step | gmsh | 4,790 | 13,155 | 0.197% | 150 / 312 / 86 | 548 | 471 |
| tilted-torus.iges | revolution | 2,046 | 6,138 | 0.282% | 7 / 144 / 34 | 185 | 450 |
| tilted-torus.iges | gmsh | 1,126 | 2,340 | 0.663% | 43 / 90 / 10 | 142 | 435 |

The coarse native setting used spacing 0.25 R and chord sag 0.04 r on both solids. Seven coarse Gmsh runs failed the curved Jacobian check. Gmsh admitted a coarser mesh on the holdout IGES solid than on its STEP counterpart. The snapshot includes every tested setting, input hash, sampled distances, signed volumes, mesh counts, CG residuals and machine configuration. Runs on the other four configurations are pending because this host has no configured outbound access. [Numerical observations](2026-12-01-torus-quadratic.json)

Run from the repository root with the CAD benchmark dependencies, the local release binding and the queue progress helper available to Python.

```bash
qrun -l "Quadratic ring torus elasticity" --progress report --interrupt restart --check-start -- \
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python demos/solver/cad_torus_quadratic.py torus-quadratic.json
```
