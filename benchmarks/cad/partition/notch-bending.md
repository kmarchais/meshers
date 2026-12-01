# End rotation of the notched solid

The 1.3 mm single-layer mesh missed on all six exchanges. Increasing to two layers brought the energy inside 2%, but the wall stress still missed on all six. Three layers passed on both STEP and IGES in the original, release and independent holdout rotations. All three wall-refined Gmsh controls missed the stress target. Uniform 1.1 mm Gmsh passed all six. Uniform 1.11 mm missed only on holdout IGES, where a 1.844% stress discrepancy plus the reference allowance reached 2.018%.

The table reports the worst relative discrepancy plus reference allowance across the six exchanges. Each setting received one fresh worker per exchange.

| Mesh control (mm) | Passed | Energy budget used | Wall stress budget used |
|---|---:|---:|---:|
| Native 1.3, one layer | 0/6 | 2.637% | 14.194% |
| Native 1.3, two layers | 0/6 | 0.361% | 2.559% |
| Native 1.3, three layers | 6/6 | 0.138% | 1.137% |
| Native 1.3, four layers | 6/6 | 0.081% | 0.727% |
| Native 1.125, three layers | 6/6 | 0.128% | 1.232% |
| Native 3, sag 0.025 | 0/6 | 0.675% | 4.331% |
| Gmsh local 3/1 | 0/6 | 1.000% | 5.207% |
| Gmsh local 3/0.75 | 0/6 | 0.870% | 3.509% |
| Gmsh local 2/1 | 0/6 | 0.417% | 3.485% |
| Gmsh uniform 1.11 | 5/6 | 0.111% | 2.018% |
| Gmsh uniform 1.1 | 6/6 | 0.109% | 1.945% |
| Gmsh uniform 0.98 | 6/6 | 0.085% | 1.564% |

Among the settings passing every exchange, native 1.3 mm with three layers and uniform Gmsh 1.1 mm minimized the free DOFs on their respective routes. Ranges below span the six exchanges. The pipeline clock includes CAD supports, meshing, exterior and geometry audits, VTKHDF skin readback, assembly, sparse direct solve and stress integration. It excludes Python startup.

| Route | Cells / nodes / free DOFs | Generate / assemble / solve (ms) | Pipeline (s) | Peak worker RSS (MiB) |
|---|---|---|---|---|
| Native | 2097–2124 / 3570–3619 / 10080–10227 | 8.7–9.8 / 114–129 / 470–490 | 0.776–0.815 | 538–544 |
| Gmsh | 1824–1845 / 3344–3373 / 8862–8949 | 52–58 / 104–111 / 560–735 | 0.903–1.070 | 550–560 |

All 72 workers completed. Each passed the geometry checks. Maximum sampled forward and reverse distances were 0.000842 and 0.000545 mm, and maximum relative volume error was 0.000687%. The [worker records](2026-12-01-notch-bending-stress.json) retain all 37 misses and the individual stage costs. The [energy pilot](2026-12-01-notch-bending.json) records the first 32 candidate solves, before the wall moment was measured.

Timings cover one trial per mesh on a Ryzen 7 7730U with 16 logical CPUs and 32,476,962,816 bytes of RAM, Ubuntu 26.04.1 x86_64. Other fleet configurations are pending because the host has no outgoing submission route. The measured wall moment averages stress along the notch and through the thickness. Peak surface stress and other loads remain unmeasured.

## Load and measurements

The solid measures 12 × 8 × 4 mm and has a semicircular edge notch of radius 1.5 mm centred at (4, 0) in the plate plane. The material is isotropic and linearly elastic, with E = 1000 MPa and ν = 0. Both end sections have prescribed displacements. The left end is clamped. At x = 12 mm, uₓ = 0.003(z − 2) mm and uᵧ = u_z = 0. This rotates the right end by 3 mrad about its mid-thickness y-axis while holding its centre fixed. All other surfaces are traction-free. The two fixed end centres produce bending with end shear.

Two observables share a 2% relative tolerance. The first is elastic energy, ½uᵀKu. The second is the first thickness moment of hoop stress on the semicylinder, weighted by sin²θ around the arc. We normalize the angular weight to unit mean and multiply the through-thickness mean of (z − 2)σ by 1.5/mm. A stress profile linear through the thickness then gives its signed outer-fibre value at z = 4 mm. The measurement integrates hoop strain by parts around the arc using the displacement trace, as in the [uniform-extension study](notch-stress-transfer.md). The angular weight vanishes at both ends of the arc.

## Independent reference

The reference uses scikit-fem vector Q2 hexahedra, trilinear geometry, order-six integration and a sparse direct solve. It builds the cross-section independently of OCC, Meshers and Gmsh. Rays run from the circular wall to the three opposing outer edges. At level n there are 3n segments around the notch, n radial intervals and (n + 1)/2 thickness intervals. The planar facets on the reference wall converge to the semicylinder with refinement. Both discretizations use the same physical stress weighting. The reference uses its own surface mapping, quadrature, elasticity assembly and end selection.

The final reference maps all Q2 geometry nodes onto the ray construction and uses radial coordinates r^1.5 to concentrate cells near the wall. It uses order-four volume integration and order-six wall integration. The planar series provides a second geometry and quadrature check.

| n | DOFs | Planar energy (N mm) | Curved energy (N mm) | Planar wall moment (MPa) | Curved wall moment (MPa) |
|---:|---:|---:|---:|---:|---:|
| 3 | 1995 | 0.053117824 | 0.053228110 | 0.16316032 | 0.18161636 |
| 5 | 7161 | 0.052907626 | 0.052915788 | 0.17831572 | 0.18452209 |
| 7 | 17415 | 0.052867969 | 0.052867381 | 0.18256578 | 0.18531605 |
| 9 | 34485 | 0.052855116 | 0.052853560 | 0.18417648 | 0.18563822 |

The finest curved reference gives 0.052853560 N mm and 0.18563822 MPa. We add the entire last refinement change to each absolute discrepancy before dividing by the finest result. The allowances are 0.0261% for energy and 0.1735% for wall stress. These are empirical estimates. The finest planar and curved wall moments differ by 0.79%, within the planar series’ 0.87% last change. Each candidate worker had a 100 s limit and each curved-reference worker had 160 s.

## Exchange audit and replay

Each Tet10 worker meshes in the imported orientation and transforms points and CAD supports back into plate coordinates. It reconstructs the exterior, checks all eight tag IDs and round-trips the Tri6 connectivity and tags through VTKHDF. Those reader arrays identify the notch and the end nodes. The solver checks that each labelled end lies at its prescribed x and spans z = 0 to 4 mm. The audit checks positive curved-cell Jacobians, relative volume error ≤ 0.1%, and sampled distances in both directions ≤ 0.01 mm for each trimmed face. The Tet10 stiffness uses the existing 14-point rule. The stress integral uses Tri6 surface quadrature.

Use the [layer-count benchmark binding](notch-layers.md) and [independent rotation fixture](../2026-12-01/sweep-rss/fine-notch.md). The numerical thread counts are one. From the repository root in the CAD solver environment, run

```bash
qrun -l 'Notch bending energy and wall stress' --progress report --interrupt restart --check-start 12 -- python demos/solver/cad_notch_bending_stress.py "$HOLDOUT_FIXTURES" benchmarks/cad/partition/2026-12-01-notch-bending-stress.json
```
