# Clamp refinement on a second sleeve

Frozen before solving on the holdout. The meridian vertices (radius, axial position in mm) are (2.5, 0), (4, 0), (4, 1.5), (3.75, 1.5), (3.25, 3.5), (3.25, 6), (2.5, 6). The thinner base, longer taper and larger bore change the aspect ratios.

Use the base-wall thickness T = 1.5 mm as the local length scale for clamp end effects. Transfer the trained linear ramp over T/2. Native background and clamp spacings are 0.625T and 0.25T. Gmsh uses 0.75T and 0.225T. Compare both against uniform meshes at their own background and the original uniform control fractions (0.5T native, 0.325T Gmsh). Use symmetric RCM and SuperLU NATURAL throughout. Apply the training geometry gates and 1% compliance tolerance including twice the last axisymmetric refinement difference. Retain every attempt on rotated STEP and IGES. Compare wall time from CAD import through audited solution.

## Physical problem and checks

A unit internal pressure acts on the bore. The base is clamped and all other surfaces are traction free. The isotropic solid has Young's modulus 2.5 and Poisson's ratio 0.25 in consistent units. The independent axisymmetric P2 triangles include the hoop strain and radial integration weight. Four uniform refinements give pressure-work compliances of 278.42631, 278.61232, 278.67733 and 278.70089. The last increment gives an empirical allowance of 0.04713 after doubling. The 3D solve uses curved ten-node tetrahedra and consistent quadratic surface tractions.

Both CAD files describe the same rotation of 0.81 radians around the line through (3, -1, 2) parallel to (1, 2, -3). The solver works in the specimen frame. The audit matches all seven solver-read patches to their finite meridian segments, checks quadratic exterior connectivity, samples distances in both directions (0.002 mm limit), and integrates signed volume (0.1% tolerance). Jacobians are sampled at quadrature points. Pressure normals must point into the wall and integrated bore area must match 30π mm² within 0.1%. The relative algebraic residual limit is 1e-8.

Each setting runs three times in a fresh worker on the Ryzen 7 7730U. Pipeline time includes CAD generation or repair, frame conversion, exterior and geometry checks, assembly, RCM, factorization, back substitution and residual evaluation. It excludes interpreter startup, reference construction and writing results. The snapshot records individual times, peak worker memory, mesh size, solver labels and failed settings. Other machines remain pending because this host has no configured outbound SSH addresses or T3 links.

From the repository root in the solver environment, replay with the thread settings in the snapshot.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
qrun -l "Clamp transfer holdout" --progress report --interrupt restart --check-start -- python demos/solver/cad_sleeve_transfer.py
```

## Results

Median pipeline seconds and compliance error including the reference allowance, in percent. Each column uses the predeclared spacing for that route. All three repetitions agreed on acceptance.

| Fixture and route | Uniform control (s / %) | Uniform background (s / %) | Clamp refinement (s / %) |
| --- | ---: | ---: | ---: |
| STEP native | 2.000 / 0.447 | 1.085 / 0.465 | 1.461 / 0.317 |
| STEP Gmsh | 6.435 / 0.247 | 0.824 / 0.937 | 2.100 / 0.279 |
| IGES native, failed residual | 2.132 / 0.261 | 1.267 / 0.465 | 1.629 / 0.317 |
| IGES Gmsh, failed generation | 0.102 | 0.035 | 0.109 |
| IGES Gmsh, sewn | 6.942 / 0.244 | 0.834 / 0.915 | 2.025 / 0.281 |

On STEP, clamp refinement improved both routes' compliance at their frozen background sizes. Both uniform backgrounds already passed. Uniform Gmsh was the quickest tested route to 1% on both formats, including sewing time on IGES.

All nine native IGES solves missed the residual gate (2.72e-7 to 5.64e-7) despite passing the geometry and compliance checks. Raw Gmsh IGES produced no Tet10 volume cells. Sewing at 1e-5 mm joined seven disconnected patches into one solid, preserving all seven tags. The repair audit checked both quadratic traces on each of four periodic seams against the original trims. The rule remains experimental.

[Measurements and configuration](2026-12-01-sleeve-transfer.json)

## Native IGES residual diagnosis

At commit `a74edda2`, replaying the uniform 0.9375 mm native case gave relative residuals of 2.723e-7 on IGES and 6.105e-14 on STEP. Both axis directions agree to within 5e-10 per component. Their axial origins differ by 25.4 mm along the axis. In the specimen frame both sections span radii 2.5–4 mm and heights 0–6 mm. IGES retained a second seam 1.207022926e-9 rad from the cut. The sweep connected the same section across this angle, adding 69 tetrahedra. One had a 3.018e-9 mm corner edge at bore radius 2.5 mm and height 0.857 mm. The longest corner edge on either mesh was 1.351 mm.

| Uniform background measurement | STEP | IGES | IGES with second seam omitted experimentally |
| --- | ---: | ---: | ---: |
| Shortest corner edge (mm) | 0.25 | 3.018e-9 | 0.25 |
| Minimum sampled curved Jacobian (mm³) | 0.1623 | 8.487e-10 | 0.1623 |
| Clamped nodes on tag 1 | 270 | 280 | 270 |
| Free stiffness diagonal range | 0.803–9.37 | 0.803–6.905e8 | 0.803–9.37 |
| RCM solution residual, extended-precision matrix-vector product | 5.50e-14 | 2.48e-7 | 5.44e-14 |
| Independent COLAMD factorization residual | 5.86e-14 | 4.59e-7 | 5.78e-14 |

The experiment modified only the seam list returned by the reader. Each run recovered tags 1–7, a bore area of 94.24749 mm² on tag 7 and signed volume of 117.64525 mm³. Relative compliance error including allowance was 0.465% throughout. The clamp covers the full base, and the extra seam layer alone reproduces the stiffness scaling and loss of residual accuracy. The diagonal range measures scaling rather than a condition number.

A separate tilted tube with a deliberately rotated bore retained two CAD seams after STEP round-trip at a separation of 1.21e-9 rad. That feature is within 0.3% of the failing separation. An angle cutoff that repairs this IGES by dropping close seams therefore lacks a reliable geometric basis. The diagnostic omission does not qualify as a production route. The fixed-error costs and failed attempts above still apply. The independent pinned Gmsh torus meridian test also passed.

## Per-rim phase experiment, 2026-12-01

Starting at `9328c17a`, the experiment sweeps a single cut and rotates the resulting Tet10 nodes about the CAD axis. It assigns angles from the endpoints of the original 3D seam edges, linearly interpolates over a triangulation in radius and height, and uses the nearest rim outside the interpolation hull. It rejects a shared rim whose endpoints differ by more than 1e-10 mm. This cutoff is an experimental choice. Faces 4 and 5 share rim 7. Their original IGES endpoints agree within 9e-16 mm even though their sewn surface generators differ by 9.32e-9 mm.

The table gives one single-threaded replay of the uniform background pressure problem above on Linux 7.0.0-44 x86_64, Ryzen 7 7730U, 16 logical CPUs, 30.25 GiB OS-visible RAM. Native spacing was 0.9375 mm and Gmsh spacing was 1.125 mm. Times include import through residual evaluation. The prototype also checks the final curved cells and Tri6 traces during generation.

| IGES route | Cells / free DOFs | Relative residual | Compliance error with allowance | Pipeline seconds |
| --- | ---: | ---: | ---: | ---: |
| Original native | 1932 / 10248 | 2.72e-7 (fails) | 0.465% | 1.215 |
| Per-rim prototype | 1863 / 9882 | 6.13e-14 | 0.465% | 1.206 |
| Gmsh raw | no Tet10 volume | | | 0.034 |
| Gmsh sewn | 879 / 5016 | 3.63e-14 | 0.915% | 0.801 |

The prototype passed the whole-cell Bernstein check, recovered tags 1–7, and accepted a budget of 1863 cells. A budget of 1862 failed. Signed volume was 117.64525 mm³ and bore area was 94.24749 mm². The maximum endpoint and quadratic edge-node errors against original straight trims were both 1.83e-8 mm on face 4. Rotation preserves the chosen radius and height, including small discrepancies introduced when reconstructing the profile.

At 0.75 mm spacing the independent tilted STEP tube with a deliberate 1.21e-9 rad offset passed the whole-cell check on all 3264 cells. Both labelled walls had quadratic cut edges within 8.44e-12 mm of their own original trim. With a 0.717 rad bore rotation the same construction still placed the seam nodes within 8.44e-12 mm, but produced a nonpositive curved Jacobian. This failure rules out shipping the interpolated nodal rotation. The replay covers one machine and one pressure spacing. It does not establish a timing advantage or validate a general twist construction.

Replay in the solver environment with the repository root and `crates/meshers-python/tests` on PYTHONPATH. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and RAYON_NUM_THREADS to 1 and run `python demos/solver/cad_sleeve_phase.py`.
