# Curved Tet10 on a stepped sleeve

The 5 mm sleeve has a 2 mm bore. Its outer radius steps from 4 mm to 3.5 mm at height 2 mm, tapers to 3 mm over the next millimetre and stays there up to the top cap. Seven labelled faces meet at circular rims. The STEP and millimetre B-rep IGES files describe the same solid. Both meshers read each file independently.

The test prescribes displacement (0.001 |x|², 0, 0) mm at every exterior node and applies a uniform body force (−0.01, 0, 0). The isotropic material has Lamé constants λ = μ = 1. Both routes use the same isoparametric Tet10 assembly, 14-point stiffness and load quadrature, and diagonally preconditioned CG. A separate 64-point quadrature measures the strain-energy norm of the error on the meshed domain. Integrating the three annular slices gives the reference norm and exact solid volume.

Admission requires relative energy error at most 1% and relative volume error at most 0.1%. The 0.002 mm sampled distance limit is 0.4% of the smallest radial step. Both directions must pass on each face. The forward check takes 28 points per Tri6 and measures distance to a finite analytic meridian segment. The reverse check takes 481 points per swept segment, including both rims, and finds witnesses on the corresponding curved triangles. A one-to-one match between the seven tags and seven analytic faces guards against missing patches. The solver independently reconstructs shared Tet10 and Tri6 connectivity and checks positive Jacobians throughout each cell using cubic Bernstein bounds.

The native tests also check midside-node distances against each original trimmed OCC face and trace the closed meridian seam after rotation. The tests apply both a quarter turn and a 0.81 rad oblique rotation to the same solid in STEP and inch-based IGES. On build `71c9adff`, only oblique IGES failed. OCC reported 1e-7 mm face and rim edge tolerances for all four files. Measuring from the first curved face axis to the planar rim centers gave maximum offsets below 1.1e-24 mm for the quarter turns, 7.33e-13 mm for oblique STEP and 7.86e-9 mm for oblique IGES. The independent 3D OCC edge circles agreed with the lifted planar trim centers to within 3e-15 mm in radial offset for oblique IGES. The shoulder and top curved-face axis origins showed the same 1.37e-9 and 7.86e-9 mm offsets. Their directions were parallel or antiparallel. Relative to the prescribed rigid transform of the original Z axis, the largest curved-axis origin offset and unsigned angular error were 5.55e-13 mm and 7.86e-14 rad for oblique STEP, and 1.84e-8 mm and 5.19e-10 rad for oblique IGES.

The recognizer now limits rim-center and curved-axis positional discrepancies to the smaller of the face tolerance and 1e-8 mm. The generator half-plane, full-turn, seam and axis direction checks keep their previous limits. Through bores with a 2e-8 mm eccentricity or a 2e-5 rad tilt exercise the rejection path in both formats.

## Results

The table reports the fastest accepted generation + assembly + solve in the tested grid. Each timing is one single-threaded observation on the Ryzen 7 7730U. Generation includes CAD import. Assembly includes the independent cell audit. The distance sampling runs outside the timed stages. Meshers uses its default minimum of 24 angular sectors. Gmsh 4.15.2 uses quadratic Delaunay tetrahedra with minimum and maximum size set to the same value.

| Format | Route | Size (mm) | Tet10 | Free DOFs | Energy error | Generation / assembly / solve (ms) | Peak MiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| STEP | revolution | 3.0 | 432 | 720 | 0.637% | 14.9 / 31.7 / 3.1 | 432 |
| STEP | gmsh | 1.0 | 927 | 1893 | 0.557% | 39.6 / 66.8 / 6.6 | 432 |
| IGES | revolution | 2.5 | 432 | 720 | 0.637% | 13.8 / 32.0 / 3.1 | 431 |
| IGES | gmsh | 1.0 | 933 | 1914 | 0.550% | 38.2 / 72.4 / 7.0 | 431 |

At 1 mm spacing Gmsh used fewer cells on both formats. At the stated error targets the revolution sweep admitted a coarser setting with 432 cells. Gmsh failed the Jacobian audit at sizes 2, 2.5 and 3 mm and missed the energy target at 1.5 mm. The snapshot retains all 28 attempts. The other four machine configurations remain pending because this host has no outgoing agent links. [Run data](2026-12-01-sleeve-quadratic.json)

Replay in the CAD benchmark environment with the local release binding.

```bash
qrun -l "Quadratic sleeve elasticity" --progress report --interrupt restart --check-start -- \
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python demos/solver/cad_sleeve_quadratic.py benchmarks/cad/corpus sleeve-quadratic.json
```

## Oblique rotation at the same controls

Replay the command above with `--oblique` and a separate output filename. The solver transforms the imported mesh back into the specimen coordinate system to apply the same manufactured field and reference integration. At 2.5 mm spacing the previously rejected IGES produced 504 Tet10 cells, 864 free DOFs and seven matched faces. The worst sampled forward and reverse distances were 0.0007763 mm and 0.0007701 mm. The independent curved-cell audit passed. The minimum sampled Jacobian ratio was 0.8574, signed volume was 127.49430 mm³ (0.00157% relative error), and energy error was 0.621%. Gmsh produced no accepted Tet10 mesh from this inch-based trimmed-face IGES across the seven sizes. Four settings failed on shared curve nodes and three returned no type-11 tetrahedra. The other four configurations remain pending. [All 28 oblique runs](2026-12-01-oblique-sleeve.json)

### Sewing the oblique IGES

With the original import options, Gmsh 4.15.2 read 14 vertices, 22 curves and seven faces. It found zero volumes. Each of the four swept faces had two separate straight trims along its meridian seam. Replaying the grid directly through the Gmsh API located the first failure at each spacing.

| Size (mm) | Raw IGES | After sewing |
| --- | --- | --- |
| 3, 2.5, 2 | Gmsh raised a shared-node error on curve 6 inside `mesh.generate(3)` | Nonpositive sampled Tet10 Jacobian |
| 1.5 | Same Gmsh error on curve 12 | Positive mapping, energy error 1.013% |
| 1, 0.65, 0.4 | Generation returned an empty list of volume element types | Accepted at all three sizes |

The driver inspected node arrays only after generation returned. At the finer sizes its type-11 error correctly reported the missing tetrahedra. No benchmark relabeling or curve-node extraction preceded any of the seven failures.

Enabling the Gmsh import options for sewing and solid creation left 13 vertices, 17 curves and zero volumes. Explicit OCC sewing and solid creation at tolerances of 1e-8, 1e-7 and 1e-6 mm gave the same counts. At 1e-5 mm it produced seven vertices, eleven curves, seven faces and one volume. This was the smallest successful tolerance tested. All three small-feature repair switches were off. Sewing and synchronization took 13.9 to 15.1 ms across the seven runs.

All seven tag numbers survived sewing. Each Tri6 patch matched its original profile segment, and the largest shift in a tagged CAD face's center of mass was 2.02e-10 mm or less. Both Tri6 traces of each meridian seam shared the endpoints and midpoint of every Line3 segment. Those nodes lay within 9.94e-9 mm of both original finite trims. On the accepted 1 mm mesh the worst forward and reverse face samples were 0.000660 and 0.000697 mm, respectively. Relative volume error was 0.00190%.

The table uses the fastest accepted setting on each route for the same manufactured elasticity problem and tolerances. Times include generation, assembly and solve. Sewn IGES generation includes repair and the additional tag and seam checks. The other three rows come from the original oblique study. Each time is one observation on the Ryzen 7 7730U.

| Input and route | Size (mm) | Tet10 | Free DOFs | Energy error | Total (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sewn IGES, Gmsh | 1 | 940 | 1932 | 0.566% | 131.0 |
| STEP, Gmsh | 1 | 933 | 1902 | 0.561% | 117.3 |
| IGES, Meshers revolution | 3 | 432 | 720 | 0.637% | 196.6 |
| STEP, Meshers revolution | 3 | 432 | 720 | 0.637% | 61.6 |

Replay with `--oblique --sewing-study` and a separate output filename. The other four configurations remain pending. [Sewn IGES runs](2026-12-01-oblique-sewn.json) · [Original oblique controls](2026-12-01-oblique-sleeve.json)
