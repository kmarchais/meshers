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

## Nearest-sector experiment, 2026-12-01

On build `3948469b`, the 0.717 rad failure occurs on the upper cap of the tilted STEP tube. Round-off puts cap nodes outside the radius-height interpolation hull. The nearest-rim fallback assigns the full bore rotation to a corner at radius 2.667 mm and zero to its edge midpoint at 3 mm. In cell 2820 the determinant at reference vertex 3 reaches −0.5314 mm³. Before rotation the minimum over all reference vertices was +0.1080 mm³. A control on the same tube interpolates the full angle by radius alone. It passes the whole-cell check and the pressure solve (0.052% Lamé error). The fallback discontinuity accounts for the observed inversion.

The experimental reindexing keeps the one-cut connectivity. On each rim it chooses the closest sector, interpolates the remaining signed angles and checks that both ends of each wall use the same sector modulo the sector count. The audit checks endpoint coordinates against original trims, coverage by projected edge intervals, and the distance of each quadratic edge's three Bézier controls to the trim segment. Convexity bounds the distance along the entire edge. Shared-rim endpoint spread peaked at 9.94e-16 mm on IGES. The largest seam bound there was 1.84e-8 mm. All seven solver-read IGES labels and all four tilted tube labels passed.

| Specimen and route | Cells / free DOFs | Pressure error | Residual | Seconds |
| --- | ---: | ---: | ---: | ---: |
| Oblique IGES, native | 1932 / 10248 | 0.465% | 2.72e-7 (fails) | 1.22 |
| Oblique IGES, sector | 1863 / 9882 | 0.465% | 6.13e-14 | 1.22 |
| Oblique IGES, sewn Gmsh | 879 / 5016 | 0.915% | 3.63e-14 | 0.77 |
| Tilted STEP, 0.717 rad, native | 3264 / 15161 | 0.0331% | 9.48e-11 N | 0.75 |
| Tilted STEP, 0.717 rad, sector | 3264 / 15161 | 0.0336% | 9.98e-11 N | 0.80 |
| Tilted STEP, 0.717 rad, Gmsh | 1380 / 7449 | 0.148% | 9.21e-11 N | 0.31 |

IGES uses the frozen clamp problem, 1% compliance tolerance and relative residual above. The tilted tubes use a 1 MPa bore load, 1000 MPa Young's modulus, Poisson ratio 0.25, axial restraint on both caps and three in-plane gauge constraints. The quadratic solver compares the bore volume change with plane-strain Lamé elasticity at inner/outer radii 2/4 mm and height 3 mm. Limits are 1% error and 1e-8 N residual. On the deliberately close 1.21e-9 rad seam the original native residual was 0.020 N. The sector result reached 9.89e-11 N and kept the two distinct trim coordinates on their own walls.

At 0.75 mm spacing the tilted tubes use 34 sectors. The 0.717 rad bore uses sector 4 and rotates by −0.02220 rad. At −2.5 sector pitches, offsets of −1e-7 and +1e-7 rad select sectors 31 and 32. The nominal tie round-trips to sector 31. At π both ends use sector 17. All six tilted sector meshes passed the whole-cell Jacobian check, accepted a budget of 3264 and rejected 3263. IGES accepted 1863 and rejected 1862.

Each route ran once, single-threaded, in one shared Python process on the Ryzen 7 7730U configuration above. Tube elapsed time includes STEP export. Budget replays are excluded. Peak RSS is cumulative. Gmsh 4.15.2, OCP 7.9.3.1.1, NumPy 2.5.3, SciPy 1.18.1 and scikit-fem 12.0.2 were installed. OMEN had read-only access. Other hosts had no configured outbound SSH address or writable link. Their runs remain pending.

The mapping remains experimental. It still uses the discontinuous fallback, and a half-sector bound alone gives no Jacobian guarantee for thinner walls or finer meridian rings. These trials cover straight trims and uniform sweeps. Replay with the solver environment and thread settings above, using `demos/solver/cad_sleeve_sector.py` as the queued script.

[Per-route measurements and rejected trials](2026-12-01-sleeve-sector.json)

## Continuous meridian phase, 2026-12-01

Starting at `2f59f601`, the prototype matches the swept mesh corners to their radius-height vertices on the zero-angle cut. Collapsing repeated sectors gives the edges of the conforming meridian triangulation, including cap edges. The wall labels prescribe a linear phase between the two rims of each straight generator. At each free vertex the phase equals the mean of its graph neighbors. Each Tet10 midpoint receives the mean of its two corner phases, including on edges that cross between sectors. This defines a continuous piecewise linear phase on the section. The final curved Jacobian still needs a separate check after rotating the nodes.

At the original failing 0.717 rad bore rotation, even the full-angle control now passes the whole-cell Bernstein check and the pressure solve, with 0.061% Lamé error. On the deliberately close 1.21e-9 rad seam, the sector prototype reduced the native absolute residual from 0.020 N to 9.95e-11 N. Both stepped-sleeve exports met the 1% compliance tolerance on 1863 prototype cells. The relative residual on IGES dropped from 2.72e-7 to 6.05e-14. Sewn Gmsh met the same tolerance at 0.915% error on 879 cells.

For the tilted tube with a 0.2 mm wall and a nominal half-sector tie, native, prototype and Gmsh gave Lamé errors of 0.00219%, 0.00399% and 0.00151% at 0.75 mm spacing. The prototype accepted 816 cells and rejected a budget of 815. The JSON includes the half-sector perturbations, wraparound, wall trace bounds, individual pressure solves, budget replays and a synthetic incompatible endpoint on a shared IGES rim.

At π, the full-angle control inverted a curved cell. The sector prototype selected sector 17 and passed.

The experiment covers uniform angular sweeps, coaxial straight generators, Tet10 cells and one spacing per route and specimen. The corner correspondence uses a fixed 1e-8 mm distance tolerance. These runs do not establish safe tolerances for differently scaled CAD models, curved trims or nonuniform sectors. Boundary checks cover solver labels, integrated measures and original seam curves. Bidirectional distances over entire CAD faces remain unmeasured. Production exposure would also require transferring the returned coordinates and diagnostics through the native mesh API.

Replay the sector script with the solver environment and single-thread settings above. The dated hardware snapshot is in the tilted-tube rows. Runs on the other machines remain pending because this host has no configured outbound addresses for them.

[Continuous-phase pressure runs and budgets](2026-12-01-sleeve-continuous.json)

## Trimmed face distances on solver-read Tri6, 2026-12-01

On build `4cdaf166`, the face audit reads both VTKHDF grids with VTK, checks the coordinates, connectivities and boundary IDs against the generated arrays, reconstructs the oriented exterior and applies the whole-cell Tet10 Bernstein check. It matches each tag independently to the physical profile and verifies the archived label order. Pressure uses those same read-back arrays with the clamp and Lamé problems described above.

The forward grid subdivides every returned Tri6 in barycentric coordinates. Each point uses all six quadratic shape functions. For these complete surfaces of revolution the distance to the finite meridian segment includes both limiting rims. The audit derives the axis, seam and limits from the original imported face. Planar caps use their two trim circles. On IGES walls it queries the trimmed OpenCASCADE face directly within 0.002 mm of the spline rims. Each level also records the OpenCASCADE distance at the largest forward witness.

The reverse grid covers the finite meridian and full azimuth, starting on the face seam. It also samples the original trim curves. Each CAD point gets a witness on a same-tag curved triangle. A bounding sphere enclosing the six quadratic Bézier controls rejects candidates outside the current vertex-distance bound. The search evaluates triangle interiors and each of the three curved edges. These are sampled upper bounds for the queried CAD points. The report retains the maxima at each nested level. Two consecutive refinements must change both maxima by at most 5% of the physical distance limit. This tests convergence at the acceptance scale and gives no continuous Hausdorff certificate.

The nominal limit is 0.002 mm. The independent 0.717 rad STEP tube also runs at half and double scale, with radii, height, mesh spacing and distance limits scaled together. Pressure and material stay fixed. Force residual tolerances scale with area. The other independent cases use a thin wall, nearly coincident azimuths and an angle crossing the periodic cut. Replay the benchmark with the solver dependencies, the Python test helpers and the single-thread settings above using `demos/solver/cad_sleeve_face_audit.py`. Each timing is one run. The report separates generation, VTK I/O plus validity, and the face audit. The Mini PC was the available configuration. The other configurations have no configured outbound address from this host and remain pending.

[Per-tag samples, convergence, timings and pressure results](2026-12-01-sleeve-faces.json)

All 24 returned meshes passed the two-sided face criteria and whole-cell validity. The continuous sector route passed pressure on all eight fixtures. On the stepped IGES its sampled maxima were 0.000232 mm forward and 0.000231 mm reverse. Sewn Gmsh reached 0.000537 and 0.000507 mm. Raw Gmsh produced no IGES Tet10 volume. Original native failed the pressure residual on that IGES and on both the nearly coincident and wrapped tube cases. On the 0.717 rad sector tube the worst reverse distances at half, unit and double scale were 0.00000454, 0.00000909 and 0.0000182 mm. Face audit time across returned meshes ranged from 0.40 to 1.78 seconds.

## Public Tet10 sleeve sweep, 2026-12-01

Starting at `5dd6d0b6`, the quadratic revolution route uses one uniform grid when all retained cuts and original straight trims lie within one millionth of the requested angular step from the cut, in either direction. The threshold limits the change to the cluster tested here. Each original trim prescribes its own rim angles. Conflicting endpoints on a shared rim select the existing global-sector route. The sweep interpolates phases along each sampled generator and sets interior meridian vertex phases to zero. Adjacent triangles share the resulting vertex values. The native sweep then computes corner quality, projects the quadratic boundary, and checks the curved mapping. This construction needs only the CAD reader and native mesher at runtime.

The paired runs used the same STEP or IGES file at the same spacing. The baseline disabled the new phase selection on the same release build. All 11 public meshes passed pressure, whole-cell validity, sampled two-sided face distances, and the original face tag checks after VTKHDF read-back. The five passing controls reproduced every coordinate, Tet10, Tri6 and tag in the same order. The six baseline pressure failures are included in the measurements.

| Fixed-spacing case | Shortest corner edge before / after (mm) | Pressure residual before / after |
| --- | ---: | ---: |
| Oblique stepped IGES | 3.02e-9 / 0.250 | 2.72e-7 / 6.12e-14 relative |
| Tilted STEP, 1.21e-9 rad | 2.42e-9 / 0.369 | 0.01996 / 9.46e-11 N |
| Tilted STEP, 2π − 1e-7 rad | 2.00e-7 / 0.369 | 1.64e-4 / 9.71e-11 N |
| Tilted STEP, 0.2 mm wall, 1.21e-9 rad | 4.60e-9 / 0.200 | 0.315 / 1.01e-10 N |

On IGES the sweep used 1863 cells and 9882 free DOFs, down from 1932 and 10248. The compliance error including reference allowance was 0.465%. Maximum sampled face distances were 0.000232 mm forward and 0.000231 mm reverse. The quadratic seam-edge control hulls lay within 1.84e-8 mm of the original lines. On the deliberately close STEP tube, the corresponding bound was 8.44e-12 mm. Each public case accepted its final cell count as the budget and rejected one fewer.

IGES generation took 0.216 s, including a second CAD read to recover original trim edges, versus 0.179 s at baseline. Assembly took 0.107 versus 0.098 s and the solve took 0.339 versus 0.351 s. These are single runs. Peak RSS is cumulative across cases. At the thin-wall spacing the Lamé response error rose from 0.000414% to 0.00246% as the residual passed its limit. The half- and double-scale close-seam cases also passed the scaled distance and force limits.

Replay with the solver environment described above using `python demos/solver/cad_sleeve_face_audit.py --public-phase`. The eleven release fixtures each ran once in a fresh process on the Ryzen 7 7730U configuration. Other configurations remain pending because this host has no configured outbound addresses for them.

[Paired public mesh, trim, budget and FEA measurements](2026-12-01-sleeve-public.json) · [Release fixture samples and configuration](2026-12-01-sleeve-phase-release.json)

## Linear tetrahedra on close sleeve trims, 2026-12-01

Starting from `cc20db63`, the linear revolution sweep uses the existing sleeve phase selection. The baseline disables that selection on the same build. On stepped IGES at 0.9375 mm, the minimum MMG quality rose from 4.02e-9 to 0.259. The clamped system's relative residual, computed as ‖Ku − f‖/‖f‖ on free degrees of freedom, fell from 1.49e-7 to 1.41e-14. Both meshes had 10.47% compliance error against the axisymmetric reference above, including its allowance.

The straight cylinder uses 1 MPa bore pressure, E = 1000 MPa, ν = 0.25, axial constraints on both caps and in-plane gauge pins. The Lamé solution gives the reference bore expansion. At 0.75 mm on the 1.21e-9 rad fixture the equilibrium residual fell from 3.78e-7 to 9.10e-11 N. This norm includes gauge-pin reactions and excludes axial cap reactions. Both meshes had 4.60% expansion error. These two pressure responses measure integrated quantities. Spatial displacement and stress errors remain unmeasured.

The sweep also covered the wrapped cut, a 0.2 mm wall, and half- and double-scale cylinders. The 0.717 rad control and ordinary stepped STEP retained identical mesh digests at the baseline spacing. Both element orders passed the close-trim endpoint and conflicting-trim fallback tests.

The table gives the first tested spacing meeting all three limits for each route. Pressure response error must be at most 1%, the sampled face distance at most 0.025 mm times scale, and the residual at most 1e-8 (relative for the clamp, N times scale squared for the cylinder). Raw Gmsh imported zero volumes from stepped IGES. The Gmsh IGES comparison sews the original seven faces before Delaunay meshing.

| Geometry | Route | Size (mm) | Tet4 | Free DOFs | Response error | Generation (s) | Assembly (s) | Solve (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Stepped IGES | public | 0.2625 | 87840 | 50400 | 0.990% | 0.188 | 0.566 | 18.447 |
| Stepped IGES | gmsh-sewn | 0.16875 | 117690 | 69882 | 0.921% | 2.015 | 0.842 | 55.006 |
| Stepped STEP | public | 0.196875 | 218496 | 120960 | 0.631% | 0.028 | 1.465 | 132.171 |
| Stepped STEP | gmsh | 0.16875 | 117898 | 70017 | 0.915% | 2.117 | 0.860 | 57.632 |
| Close cylinder | public | 0.3 | 56448 | 31413 | 0.795% | 0.011 | 0.377 | 0.602 |
| Close cylinder | gmsh | 0.21 | 57898 | 33489 | 0.849% | 0.730 | 0.414 | 0.684 |

Each returned grid was read back through VTKHDF and checked against the generated points, connectivity and tags. Exterior incidence, signed cell volumes, component volume, bore area and MMG quality were measured on the read-back coordinates. Each public run reproduced connectivity at its exact cell budget and rejected one fewer. Face distances use a four-subdivision triangle lattice forward and 17 meridian positions by 256 angles per face in reverse. These sampled maxima leave distances between samples unbounded.

Timings are single observations. RSS is a process high-water mark shared across preceding rows in each process. The two finest Gmsh rows ran in a separate process. The spacing ladder only brackets the 1% crossing. Eleven release fixtures ran once on the Ryzen 7 7730U. Other configurations remain pending because the host has no configured outbound access.

Replay from the repository root with the solver dependencies, CAD test helpers and thread settings recorded in the snapshot, using the shared compute queue.

```sh
qrun -l "Linear sleeve pressure" --progress report --interrupt restart --check-start -- python demos/solver/cad_sleeve_tet4.py
```

[Measurements and configuration](2026-12-01-sleeve-tet4.json) · [Release fixture samples](2026-12-01-sleeve-tet4-release.json)
