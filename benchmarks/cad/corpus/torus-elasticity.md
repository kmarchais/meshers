# Manufactured elasticity on the wheel torus

The Gmsh 4.15.2 example `examples/api/step_header_data.stp` contains a torus centered at the origin with axis z, major radius 1 mm and tube radius 0.2 mm. The driver verifies its wheel manifest digest and writes a temporary IGES solid with OCCT's millimetre B-rep writer (mode 1). Both readers returned one solid, one toroidal face and two seam edges without sewing. Neither route requested healing or remapped face tags. The repository stores the observations and the export procedure. Obtain the STEP original from the wheel.

## Problem and acceptance criteria

Use small-strain isotropic elasticity with Lamé constants λ = μ = 1 MPa, constant body force (−10a, 0, 0) N/mm³ and prescribed displacement on the entire toroidal boundary. The exact solution is u = (a(x² + y² + z²), 0, 0), with a = 0.001/mm and coordinates in mm. Each straight-sided Tet4 has three displacement DOFs per node. The solver interpolates the exact displacement at the tagged exterior nodes and solves for all interior DOFs using Jacobi-preconditioned CG (relative tolerance 1e-10, absolute tolerance 1e-12).

The relative error numerator integrates the squared energy norm of the gradient error on the **meshed domain**. Four symmetric tetrahedral quadrature points integrate the quadratic density exactly. The denominator uses the **exact torus**. Its squared norm is 4a² times the integral of 3x² + y² + z². For major radius R, tube radius r and volume V = 2π²Rr², the x² and y² integrals each equal V(R² + 3r²/4)/2. The z² integral equals Vr²/4. The driver independently checks all three moments and the volume against adaptive OCCT integration for each import.

Flat triangles change both the domain and the prescribed trace. The snapshot reports the maximum trace discrepancy sampled at facet centroids, first against the exact field there and then against the exact field at the closest point on the curved torus. The energy numerator excludes the domain difference. Admission therefore also requires the corpus geometry tests (1% volume, 0.024 mm two-sided sampled distance, orientation, incidence, component and face-tag checks) and a 10% relative energy limit. For each original circular seam the driver finds exterior nodes within 1e-8 mm and checks that consecutive nodes in angular order, including the wraparound pair, share an exterior triangle edge.

## Replay

From the repository root in the CAD benchmark environment with the Workbench progress module on the Python path, run

```sh
qrun -l "Wheel torus elasticity and CAD seam check" --progress report --interrupt restart --check-start -- \
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  VTK_SMP_MAX_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python demos/solver/cad_torus.py torus-elasticity.json
```

The [dated observations](2026-12-01-torus-elasticity.json) record one fresh worker per format, route and spacing on a Ryzen 7 7730U. Generation includes CAD import. Assembly includes quadrature setup, and solve includes boundary elimination. Peak RSS covers the worker, including the geometry audit. The four spacings bracket the volume threshold observed in the earlier corpus study. These are single-run costs at tested spacings. Other machine configurations are pending because this benchmark host has no configured outbound access to them.

## Measured results

| Format | Route | Spacing (mm) | Free DOFs | Volume error | Relative energy error | Admission |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| STEP | meshers-revolution | 0.200 | 2,850 | 1.093% | 5.128% | missed_target |
| STEP | meshers-revolution | 0.150 | 3,825 | 0.892% | 4.014% | accepted |
| STEP | gmsh-delaunay | 0.075 | 2,181 | 1.707% | 2.889% | missed_target |
| STEP | gmsh-delaunay | 0.050 | 9,222 | 0.760% | 1.924% | accepted |
| IGES | meshers-revolution | 0.200 | 2,964 | 1.093% | 5.138% | missed_target |
| IGES | meshers-revolution | 0.150 | 3,978 | 0.892% | 4.026% | accepted |
| IGES | gmsh-delaunay | 0.075 | 2,175 | 1.707% | 2.891% | missed_target |
| IGES | gmsh-delaunay | 0.050 | 9,198 | 0.765% | 1.928% | accepted |

All eight meshes preserved both closed seam loops and passed the energy limit. The coarser spacing for each route failed the volume limit in both formats.

## Curvature sizing

For the curvature study, add `--curvature` to the replay command and use a separate output file. The driver checks the wheel STEP and a checked-in IGES export by SHA-256. Every route reads the same bytes for a given format. Meshers combines the specified spacing with a maximum sag on analytic circles. Gmsh uses the stated elements per full circle in `Mesh.MeshSizeFromCurvature`, a zero minimum size and a 0.24 mm maximum. The snapshot's Gmsh options list the shared defaults, and each row records the curvature override.

Each setting runs in three fresh workers per format. Cold wall time starts before spawning Python and ends when the parent receives the first result. Warm wall time covers a second complete evaluation in that worker. Both include import of the CAD solid, reference integration, generation, geometry and seam checks, assembly, solve, error integration and result transfer. Generation, assembly and solve also have separate timers. Gmsh initializes and finalizes on each evaluation. The operating system may cache files across all runs. Timing excludes fixture preparation, JSON output and worker shutdown. Peak RSS is the worker's lifetime high-water mark.

Across the [144 evaluations](2026-12-01-torus-curvature.json), 60 passed and 84 missed a target. Ranking settings that passed every evaluation by the median warm generation, assembly and solve total, Meshers revolution took 151 ms on STEP and 152 ms on IGES at 0.20 mm spacing and 0.001 mm chord tolerance. Both Gmsh routes were fastest at 24 elements per circle among their passing settings. HXT took 385 ms on STEP and 382 ms on IGES. Delaunay took 684 ms and 692 ms respectively. These stage totals exclude audit and import startup overhead. The snapshot also records cold and warm wall times including verification.
