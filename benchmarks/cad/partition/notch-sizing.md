# Length-aware CAD sizing and notch elasticity, 2026-12-01

On the release-rotation IGES notch at 0.8 mm, length-aware sizing removed one axial layer. Assembly and solve together took 2.09 s, down from 2.46 s. Relative energy error rose from 0.200% to 0.218%. Gmsh took 0.89 s for assembly and solve at 0.358% error. All three met a common 0.5% energy tolerance and the 0.015 mm sampled boundary tolerance. These are single fresh workers per setting. The timings do not establish a repeatable speedup.

| Release IGES, 0.8 mm | Tet10 | Free DOFs | Generate ms | Assemble s | Solve s | CG iterations | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Baseline prism | 9,792 | 33,957 | 12.5 | 2.027 | 0.435 | 210 | 577 |
| Integrated prism | 8,160 | 27,783 | 13.4 | 1.731 | 0.357 | 204 | 559 |
| Gmsh | 3,877 | 11,271 | 86.4 | 0.802 | 0.085 | 134 | 540 |

## Full-solid convergence

The three settings were 4, 2 and 0.8 mm with each generator's default rim sizing. All 54 runs passed the existing 10% field limit. The largest sampled bidirectional boundary distance was 0.003415 mm. At the tighter 0.5% field limit, all 36 coarser runs missed and all 18 finest runs passed. The table gives minimum and maximum relative energy errors across original, release rotation and independent rotation in STEP and IGES. Only release IGES at 0.8 mm changed cell count or field error between the two prism builds.

| Bulk spacing, mm | Baseline prism | Integrated prism | Gmsh |
|---:|---:|---:|---:|
| 4 | 2.526–4.275% | 2.526–4.275% | 3.278–4.529% |
| 2 | 1.012–1.196% | 1.012–1.196% | 1.506–2.098% |
| 0.8 | 0.163–0.245% | 0.163–0.245% | 0.292–0.420% |

The problem is isotropic linear elasticity with E = 2.5 MPa and ν = 0.25. For global x in mm relative to the CAD volume centroid, every exterior node receives displacement (0.0001x³, 0, 0) mm and the body force is (−0.0018x, 0, 0) N/mm³. Both routes use curved Tet10, 125-point stiffness and load quadrature, and diagonally preconditioned CG with relative tolerance 1e-10 and absolute tolerance 1e-12. The field error uses 343 points and an independent 16-point-per-coordinate integral over the analytic notched solid. Holding global x fixed changes the load relative to the notch when the solid rotates. Compare routes within each orientation.

The [curved notch protocol](notch-curved.md) describes the face-by-face forward and reverse samples, VTKHDF label round trip, conformity and curved determinant checks. Gmsh 4.15.2 used Delaunay, seed 1 and curved second-order elevation. [Full-solid records](2026-12-01-notch-convergence.json) include each distance refinement, integrated volume, cell quality, field error, quadrature sensitivity, residual, generation, assembly, solve, complete worker time and peak RSS.

## Independent rotation at 0.25 mm

The [full-mesh measurements](../2026-12-01/sweep-rss/fine-notch.md) found that integrated IGES gained 1,392 tetrahedra and the minimum curved determinant fell from 0.004634 to 0.004511. To test the actual fine triangulation with a smaller assembled system, we extracted the first 0.25 mm of the extrusion from each build's complete mesh. STEP and IGES both have 16 layers here. We retained the original Tet10 coordinates, reconstructed and checked the Tri6 exterior and applied the manufactured displacement on the new cut face as well. The reference integral covers the same thin slab and keeps the full solid's load origin. The extra Dirichlet face changes the stiffness problem. Full-depth 0.25 mm field errors, timings and memory remain unmeasured.

| Fine layer | Tet10 | Free DOFs | Energy error | CG iterations | Full generation ms | Layer assembly s | Layer solve ms | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| STEP baseline | 15,735 | 30,972 | 0.023703% | 55 | 134 | 3.233 | 63 | 674 |
| STEP integrated | 15,735 | 30,972 | 0.023703% | 55 | 137 | 3.212 | 63 | 676 |
| IGES baseline | 15,888 | 31,275 | 0.023456% | 56 | 136 | 3.526 | 75 | 652 |
| IGES integrated | 15,975 | 31,452 | 0.023391% | 56 | 144 | 3.232 | 65 | 654 |

The IGES slab reproduces the fine mesh's minimum determinant to the reported precision. The extra 177 free DOFs and lower determinant coincided with a 0.000065 percentage-point reduction in energy error and the same CG iteration count. All four integrated volumes were within 6e-8 relative of the analytic slab volume. The 125- and 343-point error estimates differed by less than 1e-14. The slab check did not repeat the sampled boundary-distance audit. [Fine-layer worker records](2026-12-01-notch-layer.json)

## Replay and availability

The December 1 measurements used the default release extensions from 6f8ad717 (baseline) and 0214660c (integrated), AMD Ryzen 7 7730U, 16 logical CPUs, 31,715,784 KiB usable RAM, Ubuntu 26.04.1 LTS x86_64, one OpenBLAS and one OpenMP thread. Other fleet configurations are pending because this machine has no authorized outgoing job submission route. An initial launch started before the bulk-spacing worker parameter was installed. Thirteen workers failed with an unexpected keyword argument. The full-solid replay ran all cases in fresh processes.

Build each revision in its own package directory. Use the curved notch study's Python environment, set its import path to the integrated package, and generate the independent fixtures with the [fine notch replay](../2026-12-01/sweep-rss/fine-notch.md). Run each command in the project queue. The baseline argument is the directory containing the baseline meshers package and its release extension. The JSON files record the SHA-256 of every exchange input.

```sh
qrun -l "Notch sizing convergence" --progress report --interrupt restart --check-start 6 -- python demos/solver/cad_notch_sizing.py "$BASELINE_PACKAGE_DIR" "$HOLDOUT_FIXTURES" convergence.json
qrun -l "Fine notch layer" --progress report --interrupt restart --check-start 6 -- python demos/solver/cad_notch_sizing.py "$BASELINE_PACKAGE_DIR" "$HOLDOUT_FIXTURES" layer.json --slabs
```
