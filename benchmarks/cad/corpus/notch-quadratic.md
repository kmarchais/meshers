# Quadratic prism with a semicircular edge notch

A 1.5 mm radius cylinder centred at (4, 0) cuts through the front edge of a 12 × 8 × 4 mm plate. The cut produces a half-cylinder and two separate coplanar front faces. At commit `24bb06a635b1efe8094939413889c6f473298f4a`, the following call raised `ValueError: Quadratic prism walls require complete circular rims`.

```python
import meshers

meshers.generate_cad("benchmarks/cad/fixtures/notch.step", method="prism", size=2, order=2)
```

The profile tests also cover a 270° circular sector and a rotated 10 × 12 × 4 mm plate with a 2 mm radius notch. They check Tri6 nodes against the eight original STEP or IGES face tags on the rotated plate. Its six side seams each span four layers. The two incident walls share every seam node, and each seam midpoint equals the average of its endpoints.

## Axial extension

Both routes use the same pinned exchange file. Clamp the bottom cap and prescribe a 0.004 mm axial displacement on the top cap with free lateral motion. The side walls are traction-free. With Young's modulus 1000 MPa and Poisson's ratio zero, uniform extension gives a top reaction of (96 − 1.125π) N and a signed volume of (384 − 4.5π) mm³. This load measures cross-sectional area and cap boundary conditions. It gives no stress-concentration estimate at the notch.

The Tet10 assembly uses 14-point volume quadrature and SciPy's sparse direct solver. Acceptance requires a positive whole-cell Jacobian bound, a conforming Tri6 exterior with all eight labels, sampled distance within 0.01 mm in each direction and relative reaction and volume errors within 0.1%. The forward test samples each Tri6 on a six-subdivision barycentric grid. Reverse witnesses cover the notch at 37 angles (including both rails) and seven heights, a 9 × 9 grid on each planar rectangle and the semicircular cap rims.

Meshers uses default chord spacing. Gmsh 4.15.2 uses Delaunay tetrahedra, second-order elevation and seed 1. Both read STEP and solid B-rep IGES directly at 1 and 2 mm target sizes. An additional Gmsh control sews the IGES at 1e-7 mm and makes a solid. Generation time includes this repair. Each setting ran once with one numerical thread on the Ryzen 7 7730U. The snapshot includes the Gmsh options, worker peak RSS, cell counts and mapping metrics. [All settings and measurements](2026-12-01-notch-quadratic.json)

Replay with the environment and shared queue described in the [plate study](plate-quadratic.md).

```sh
python demos/solver/cad_plate_quadratic.py --fixture notch benchmarks/cad/corpus/2026-12-01-notch-quadratic.json
```

All ten settings passed. At the common 2 mm STEP spacing, the prism generated the mesh sooner and resolved the reaction more accurately. Gmsh used fewer degrees of freedom and finished assembly and solve sooner.

| Route | Free DOFs | Reaction error | Generation | Assembly | Solve |
| --- | ---: | ---: | ---: | ---: | ---: |
| prism | 3267 | 0.000037% | 9.1 ms | 45.9 ms | 57.2 ms |
| gmsh | 1852 | 0.003715% | 23.7 ms | 25.2 ms | 18.7 ms |

The same release binding passed all eleven implicit release fixtures in fresh processes. Runs on the other four configurations are pending because this host has no configured submission route to them. [Release fixture samples](2026-12-01-notch-release.json)
