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

## Tension along the plate

At x = 0 and 12 mm, prescribe (uₓ, uᵧ) = (0, 0) and (0.012, 0) mm respectively. Fix u_z on the bottom cap. The other displacement components are free. The material and Tet10 formulation match the axial test. The plate without the notch would carry 1 MPa under the same extension.

Measure hoop stress on the semicylinder, averaged through its 4 mm height and weighted by sin²θ along the arc. θ runs from 0 to π around (4, 0), so the weight peaks at the notch root. The normalized integral measures stress over a finite region. With zero Poisson ratio the hoop stress is E times hoop strain. Integration by parts gives the density E/R times (uᵣ sin²θ − 2uθ sinθ cosθ). The endpoint terms vanish at both rails. The Tet10 solve integrates this density using the mapped Tri6 notch wall and divides by 4Rπ/2.

The independent reference uses linear plane triangles on radial layers between the semicircle and the right, top and left edges of the rectangle. The two open ends of each layer lie on the two front faces. The in-plane solution extends through the thickness with u_z = 0 because the material has zero Poisson ratio and the lateral loading is uniform in z. Doubling radial and angular resolution gave 1.713733, 1.781731, 1.802903, 1.808606 and 1.810064 MPa. The finest mesh had 111,361 nodes. Acceptance adds the last relative change (0.0805%) to the measured stress error and requires the sum to stay within 2%. Each mesh must also pass the geometry, volume and label checks above.

Gmsh uses bulk sizes of 2 and 3 mm and wall sizes of 0.5, 0.75 and 1 mm. Its target size grows linearly to the bulk size at a radial distance of 1.5 mm from the notch. The prism uses the same bulk sizes with chord sag tolerances of 0.008, 0.025 and 0.075 mm. Each setting runs three times per format. Controls include uniform 0.8 mm Gmsh, the default 2 mm prism, and Gmsh with IGES sewing at bulk size 2 mm and wall size 0.75 mm.

Replay in the plate study environment.

```sh
python demos/solver/cad_plate_bore.py --fixture notch --local-refinement benchmarks/cad/corpus/2026-12-01-notch-stress.json
```

The table gives the fastest accepted direct import by median elapsed time across three fresh workers on the Ryzen 7 7730U. Each used a bulk size of 3 mm. The prism used 0.025 mm chord sag and Gmsh used a 1 mm notch wall size. Elapsed time includes worker startup, import, geometry checks, assembly, solve and stress evaluation. The stage times and peak RSS are medians for the same settings.

| Format | Route | Cells | Nodes | Free DOFs | Stress error + allowance | Generate (s) | Assemble (s) | Solve (s) | Elapsed (s) | Peak RSS (MiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| STEP | Prism | 426 | 830 | 2,184 | 0.580% | 0.009 | 0.026 | 0.022 | 1.083 | 430 |
| STEP | Gmsh | 415 | 862 | 2,278 | 1.903% | 0.043 | 0.026 | 0.029 | 1.122 | 448 |
| IGES | Prism | 426 | 830 | 2,184 | 0.580% | 0.008 | 0.026 | 0.022 | 1.060 | 427 |
| IGES | Gmsh | 415 | 862 | 2,278 | 1.903% | 0.041 | 0.026 | 0.029 | 1.116 | 446 |

All 87 solves completed and passed the geometry checks. Seventy-five met the stress target. All twelve misses used 0.075 mm prism chord sag. The sewn IGES control met the stress target in all three runs. Runs on the four other configurations remain pending because this host has no configured submission route to them. [Reference and all 87 solves](2026-12-01-notch-stress.json)
