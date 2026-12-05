# Fine rotated-notch prism counts, 2026-12-01

At 0.25 mm each cap triangle generates three tetrahedra per layer. The STEP mesh has 5,243 cap triangles and 16 layers. IGES has 5,304 and 17. Holding the IGES cap fixed, its extra layer accounts for 15,912 of the 18,840 additional cells. The remaining 2,928 come from 61 additional cap triangles over 16 layers.

The imported sweep lengths divided by spacing are 15.999999999999815 and 16.00000000324019. Subtracting the production allowance of 1e-9 before taking the ceiling still gives 17 for IGES. Both readers select caps 3 and 5. Straight wall 1 gets 32 and 33 segments respectively. Circular wall 6 gets 19 in both. The cap uses constrained Delaunay refinement with fixed boundary edges and a maximum area of √3 × spacing² / 4. Matching boundary counts leaves the refiner free to choose different interior vertices.

A diagnostic spacing of 0.25000000025 mm restores 16 IGES layers and matching wall counts. IGES then has 5,333 cap triangles, 90 more than STEP. For an independent rotation of the same analytic solid, both formats already have 16 layers at 0.25 mm. Straight wall 4 gets 48 and 49 segments. Raising the spacing by the same amount removes the extra segment but increases IGES cap triangles from 5,296 to 5,325. The perturbed spacing also changes the area threshold, so this experiment does not isolate a particular interior triangulation decision.

On the release fixture, all-exterior Dirichlet displacement leaves 959,760 free scalar displacement DOFs for STEP and 1,033,659 for IGES. Assembly visits 7.49% more elements. Fine-grid assembly time, solve time and energy error remain unmeasured. The release comparison recorded 117 and 128 ms warm generation medians. A repeat gave 110 and 104 ms, so the timing penalty was not consistent. Both rotations passed exterior conformity, positive Gmsh minimum curved determinant, analytic volume within 1e-6 relative, exact budget acceptance and rejection at one fewer cell. Both retained tags 1 through 8. Fine bidirectional boundary distances and shape quantiles were not measured.

A minimal candidate is to express near-integer rounding for straight edges and sweep heights in length units, capped at a small fraction of spacing. Apply the same rule in budget preflight and native generation. Leave rim sampling and cap refinement alone. The holdout and timings give no basis for tuning cap refinement to equalize counts. No production default changed.

## Replay

Use revision 2dc432e3, its release extension, one OpenBLAS and one OpenMP thread, on the Ryzen 7 7730U configuration in the adjacent README. Other configurations are pending. Generate the independent exchange files with benchmarks/cad/fixtures/generate.py in a scratch directory, changing its rotation to 1.17 radians about (−4, 7, 2) with direction (3, −2, 5). Run the following worker in the project queue for each rotation and extension, substituting the fixture path.

    python -m benchmarks.cad.coordinate_holdout benchmarks/cad/fixtures/rotated-notch.iges

The adjacent fine-notch.json records both spacing probes. Each timing batch used four public order-2 prism calls per case and took the median of calls two through four. Cap counts use the first cap tag returned by read_profile. Free DOFs count three times the number of nodes absent from the returned Tri6 skin. Geometry and budget checks used the coordinate_holdout worker at the nominal spacing only.

## Length-aware counting results, 2026-12-01

Straight trims and axial layers now allow 1e-8 mm above a spacing multiple, capped at 1e-7 of one interval for small spacings. The full CAD length determines the returned coordinates. The two limits cover the exchange residuals in this study and preserve the extra subdivision for a genuine 1e-6 mm increase. A STEP cube with each side 1e-6 mm above four intervals needed five subdivisions on every side and five layers at both requested spacings.

Both builds used the default release extension, one OpenBLAS thread and one OpenMP thread on the Ryzen 7 7730U configuration in the adjacent README. Baseline revision was 6f8ad717. The independent rotation used the replay parameters above. Other machines are pending.

| IGES at 0.25 mm | Layers before / after | Cap triangles before / after | Tet10 cells before / after | Minimum curved determinant before / after |
| --- | ---: | ---: | ---: | ---: |
| Release | 17 / 16 | 5,304 / 5,333 | 270,504 / 255,984 | 0.004308 / 0.004511 |
| Independent rotation | 16 / 16 | 5,296 / 5,325 | 254,208 / 255,600 | 0.004634 / 0.004511 |

The independent IGES mesh gained 1,392 tetrahedra and 5,487 free displacement DOFs despite removing one straight segment. Both fine STEP meshes retained their counts. At 4 mm all counts matched their respective baselines, including the independent circular wall with 12 STEP segments and 13 IGES segments.

All 16 meshes passed the Tri6 exterior conformity check, retained face tags 1 through 8, had positive minimum curved determinant and integrated to within 3.74e-7 relative error of the analytic volume. The public prism call accepted each exact budget and rejected one fewer cell. At the smallest positive binary64 spacing, prism, annular tetrahedra and annular Hex8 all rejected the tube on budget. At the largest finite spacing all returned one axial layer. Bidirectional surface distance, shape quantiles and solve costs remain unmeasured.

The companion [measurements](length-aware-counts.json) give counts per wall, layers, cap triangles, total nodes and cells, free scalar displacement DOFs, Gmsh minimum determinant and Gauss3 volume for each case.
