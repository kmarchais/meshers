# STEP examples from the Gmsh wheel

The Gmsh 4.15.2 wheel ships six STEP files under `share/doc/gmsh`. Four have distinct SHA-256 digests. The driver locates the originals through the installed distribution, verifies each digest, and records the paths of byte-identical copies. The [manifest](SHA256SUMS) pins one file per digest.

| Wheel example | Solids | Faces by OCC support type | Longest extent (mm) |
| --- | ---: | --- | ---: |
| `tutorials/t20_data.step` (also `examples/boolean/component8.step`) | 1 | 21 B-spline | 36.9504 |
| `examples/api/as1-tu-203.stp` (also `examples/boolean/as1-tu-203.stp`) | 18 | 90 planar, 70 B-spline | 200 |
| `examples/api/step_boundary_colors.stp` | 1 | 6 planar | 100 |
| `examples/api/step_header_data.stp` | 1 | 1 toroidal | 2.4 |

## Run the comparison

Use the repository development environment with `cadquery-ocp-novtk==7.9.3.1.1` for the geometry audit and `gmsh==4.15.2`. Linux needs the GLU runtime. On a queue host, make the Workbench `pueue_progress` module importable. From the repository root, run

```sh
qrun -l "Compare Gmsh STEP examples" --progress report --interrupt restart --check-start -- \
  python -m tools.cad_corpus --output cad-corpus.json
```

For the recorded smoke comparison, add `--case tutorials/t20_data.step examples/api/as1-tu-203.stp`. Use `--inventory-only` to check the four inputs without meshing. Each run records the worker settings, hardware, installed Meshers hashes, and the digest of each benchmark source file.

## What qualifies

The driver transfers every STEP root into millimetres. It requires exactly one solid, closed shells, a valid B-rep, positive OCC volume, and no loose geometry. The AS1 assembly stays in the inventory with a volume for each of its 18 solids. Every route reports `outside_single_solid_scope` for it. An assembly study would also need to preserve the part identities and evaluate the interfaces.

The target edge length is the longest axis-aligned CAD extent divided by 12. Gmsh Delaunay and HXT use the same fixed mesh size, surface algorithm, seed, and single-thread settings as the [fixture benchmark](../README.md). Meshers calls `generate_cad` with `method="prism"`. Native workers have 120 seconds each, including validation. One observation per route measures fixed-size coverage.

An `ok` mesh has positive Tet4 volumes, one connected component, and a closed Tri3 surface equal to the tetrahedral exterior. The audit checks orientation, face incidence, Euler characteristic, unused and coincident nodes, and the presence of every imported face tag. Two geometry checks must also pass.

- The component's signed volume must be within 1% of the OCC solid volume. OCC integrates the original CAD surfaces with an adaptive integration tolerance of 1e-9 per face.
- Both sampled boundary distances must be at most 1% of the longest CAD extent. For each tagged triangle, the audit measures its vertices, edge midpoints and centroid against the corresponding trimmed OCC face. In reverse it locates points from a 9 × 9 parameter grid inside or on each trimmed face, plus nine parameter samples per edge, against triangles with the same tag. The reported maxima apply to these samples.

A prism geometry rejection, a worker error, a timeout, an invalid returned mesh, and a missed geometry tolerance have separate statuses. Face tags identify OCC faces. STEP color preservation is unmeasured.

## Smoke record, 2026-11-30

On the Ryzen 7 7730U configuration, Open CASCADE transferred all four distinct models. The [smoke snapshot](2026-11-30-smoke.json) covers the tutorial component and the assembly guard. The [cube and torus comparison](2026-12-01-cube-torus.json) covers five routes at 12 divisions. Meshers prism and mapped and both Gmsh routes passed on the cube. All three routes that generated a torus mesh missed the 1% volume tolerance. Meshers revolution first passed at [16 tested divisions](2026-12-01-torus-div16.json). Gmsh Delaunay and HXT missed the tolerance at [24](2026-12-01-torus-div24.json) and [32 divisions](2026-12-01-torus-div32.json) and passed at [48 divisions](2026-12-01-torus-div48.json). These comparisons measure geometry on one CPU configuration.

At 3.0792 mm requested spacing, Gmsh Delaunay returned 4,100 tetrahedra on the tutorial component and HXT returned 3,818. Both covered all 21 faces. The maximum sampled boundary distance was 0.1414 mm for each mesh. Their signed volumes were 0.519% above the OCC reference of 18,384.50 mm³. Meshers rejected the component at the planar-or-cylindrical support check.

## Benchmark a local STEP or IGES file

Pass one or more files with distinct basenames to `--input`. The output records each basename, SHA-256 digest, units, CAD topology and original face count. Inventory and meshing each have a separate 120-second worker budget. For an IGES face set, the inventory records whether the faces sew to a single closed reference solid. Each mesher still reads the original exchange file.

```sh
python -m tools.cad_corpus --input sleeve.iges --divisions 16 \
  --route gmsh-hxt meshers-revolution --output sleeve-comparison.json
```

The `meshers` route uses the default prism method. Select `meshers-annular`, `meshers-revolution` or `meshers-polyhedral` to test their shape coverage. A rejected input keeps the reader's reason. The face-by-face distance and original label checks use the same criteria as the wheel examples.


## Mapped Tet4 grid on a rotated frustum

The [fixed-spacing snapshot](../2026-11-30/mapped-grid.json) records the rotated
STEP frustum and the box fixture at 12 divisions of each longest extent.
At 0.811873 mm on the frustum, the mapped grid reduced the clipped grid's
4,448 tetrahedra to 1,728 and raised fifth-percentile MMG quality from 0.306
to 0.550. HXT used 1,173 tetrahedra at 0.455. On the box, the mapped grid
reduced the count from 5,312 to 2,304 while fifth-percentile quality fell
from 0.716 to 0.657. All six meshes passed the topology and sampled trimmed-face
checks above. The timings are single import-to-array observations on the Ryzen
7 7730U. Peak memory, solver error and other configurations remain unmeasured.

```sh
python -m tools.cad_corpus --input frustum-step.step benchmarks/cad/fixtures/box.step \
  --divisions 12 --route meshers-mapped meshers-polyhedral gmsh-hxt --output mapped-grid.json
```

## B-spline component and four-face control

At the smoke record's 3.0792 mm target, all five native CAD methods reject the
component before returning cells. Prism and annular reject the supports,
revolution rejects the first B-spline support, and mapped and polyhedral reach
the eight-face limit. The earlier Gmsh meshes above remain the fixed-spacing
reference. The [probe record](2026-11-30-bspline.json) includes the exact errors,
installed package hashes, and the per-face measurements.

OCC finds one valid closed shell with 28 vertices, 48 edges and 22 wires.
Face 1 has two wires. The other 20 faces each have one. The shell's Euler
characteristic is zero. Seven patches have degree (1, 1), twelve have one
linear and one quadratic direction, and faces 4 and 21 are biquadratic.
The paired bore faces 17 and 18 extend between the two chamfer bands.

To test a boundary-first volume construction, the probe tessellates the original
trimmed faces with OCC at 0.1 mm absolute deflection and 0.25 radians angular
deflection. It rounds coordinates to seven decimal places in millimetres to
identify shared vertices. All 1,842 skin edges have two incident triangles.
SciPy/Qhull tetrahedralizes the 614 distinct points. All 436 patch boundary
segments occur among its tetrahedron edges, but 60 of 1,228 original triangles
are absent even before removing exterior tetrahedra. Faces 4 and 21 each lose
six triangles, and bore faces 17 and 18 lose 22 and 26 respectively.
Filtering tetrahedra alone cannot return this fixed skin. A volume constructor
using that skin needs to recover missing facets, or permit retriangulation
within each trimmed face and validate the resulting exterior. Edge incidence
alone does not measure distance to CAD.

A smaller replay uses the repository's four-face tube. Native annular meshing
returns 3,420 Tet4s on its analytic STEP. Converting its surfaces and curves to
NURBS and round-tripping through STEP preserves the four faces and changes OCC
volume by 0.000029 mm³. The same native call then rejects its circular-profile
test. Recovering circles from rational spline trims is a first recognition
test for this control. For the boundary-first approach, the converted tube
reproduces the facet problem with 226 vertices and 106 missing triangles out
of 452. This provides a small test before attempting the component's mixed
supports. Volume accuracy, labeled distance and solver cost for a native
component mesh remain unmeasured.

Run from the repository root in the CAD benchmark environment with SciPy:

```sh
OPENBLAS_NUM_THREADS=1 python -m tools.cad_bspline_probe --output bspline-probe.json
```

The wheel carries Gmsh's GPL v2-or-later license. The component's STEP header
has empty author and organization fields, and the tutorial imports it without
a separate asset license. The probe resolves the digest-pinned installed
example. The smaller control derives from the repository fixture at run time.

### Native volume on the four-face NURBS control

OCC recognized both complete NURBS rims as circles. Their fitted centres
were 7.1e-14 mm apart. The circle-fit gaps were 2.25e-13 and 3.66e-13 mm.
The opt-in annular method now credits the sum of those gaps when checking
concentricity, up to one additional 64-ulp allowance. The import tolerance
still caps the total. The straight rails, matching caps and cylindrical
supports pass the existing right-prism checks.

At 0.8333 mm requested spacing, both meshes passed the corpus audit on the
round-tripped STEP. The native mesh enclosed 200.1470 mm³ in one component
against OCC's 201.0619 mm³. Its 1,216 labeled triangles matched the oriented
exterior and every tetrahedron had positive signed volume.

| Tube route | Nodes | Tet4s | Max sampled two-sided distance (mm) | Relative volume error | Minimum MMG quality | Import to arrays (s, one run) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers annular | 912 | 3,420 | 0.01708 | 0.4550% | 0.492 | 0.0141 |
| Gmsh HXT | 639 | 1,949 | 0.03617 | 0.0124% | 0.301 | 0.0586 |

At 3.0792 mm spacing, the annular method rejected the 21-face holdout at
support recognition. HXT returned 3,818 tetrahedra with a 0.1414 mm sampled
boundary error and 0.519% volume error. The [run record](2026-12-01-nurbs-annulus.json)
includes the rejection, per-face distances, quality distributions, input digests
and machine configuration. These are fixed-spacing geometry measurements on
one Linux CPU configuration.

Replay with the pinned Gmsh wheel in the CAD benchmark environment. The STEP
exporter timestamps its header, so a fresh tube export gets a different file digest.

```sh
python - <<'PY'
from pathlib import Path
from tools.cad_bspline_probe import write_nurbs_tube
write_nurbs_tube(Path("benchmarks/cad/fixtures/tube.step"), Path("meshers-nurbs-fit.step"))
PY
holdout=$(python -c 'from tools.cad_corpus import _wheel_files; print(_wheel_files()[0]["tutorials/t20_data.step"])')
python -m tools.cad_corpus --input meshers-nurbs-fit.step "$holdout" \
  --divisions 12 --route meshers-annular gmsh-hxt --output nurbs-annulus.json
```
