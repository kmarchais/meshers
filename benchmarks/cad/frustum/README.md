# Elasticity on the rotated frustum

The pinned STEP file contains a single 112 mm³ solid bounded by six planar faces. The study uses the tetrahedron benchmark's manufactured sinusoidal displacement, body force, material, Tet4 assembly, Dirichlet reduction, CG settings and error limits. Set the dimensionless coordinates to (x − [10, −18, 120] mm) / 6 mm. Prescribe the exact displacement on every boundary node. The solver counts nodes on each of the six original tags. The post-solve audit checks those tagged triangles against the corresponding trimmed OCC faces and the tetrahedral boundary. [Physical problem and cost definitions](../tetrahedron/README.md)

Integrate the frustum's exact displacement and strain-energy norms using the same 64-point rule as the error numerators. An independent integration formed tetrahedra from the eight CAD vertices' convex hull triangles and their common centroid. Product Gauss rules of orders 10 and 14 both gave norms of 0.30456174 and 1.66614527. The per-mesh norms differed by at most 2.7 parts per million across the sweep.

Run from the repository root with its Python environment and Gmsh runtime libraries available.

```sh
qrun -l 'Frustum elasticity' --progress report --interrupt restart --check-start --wait python -m tools.cad_tetrahedron --format frustum-step --route mapped polyhedral gmsh-delaunay gmsh-hxt --divisions 4 6 8 10 12 --repeats 3 --output benchmarks/cad/2026-11-30/frustum-elasticity.json
```

On the Ryzen 7 7730U, 24 of 60 runs passed both the 5% displacement and 20% energy error limits. All 60 passed the geometry checks. Maximum sampled two-sided boundary distance was 1.73 × 10⁻¹¹ mm and maximum relative signed volume error was 6.79 × 10⁻¹³. Each row below uses the fastest tested spacing at which all three repeats passed. Costs are medians, and RSS is the worker high-water mark through the solve. The cold total adds backend and solver imports. [Run records and controls](../2026-11-30/frustum-elasticity.json)

| Route | Spacing (mm) | Tet4 | Free DOFs | L² error | Energy error | Mesh + assembly + solve (ms) | Cold total (ms) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mapped | 0.6 | 4320 | 1512 | 2.68% | 18.77% | 60.2 | 691 | 382 |
| Polyhedral | 1.0 | 2573 | 597 | 2.63% | 17.13% | 88.7 | 733 | 373 |
| Gmsh HXT | 0.5 | 4240 | 1017 | 2.15% | 17.60% | 102.1 | 267 | 125 |
| Gmsh Delaunay | 0.5 | 4584 | 1191 | 1.92% | 16.44% | 117.6 | 266 | 127 |

The mapped route took 17.4 ms to mesh, 36.5 ms to assemble and 6.3 ms to solve. Its generation time accounts for its lead in the combined timing. Gmsh had the shortest cold totals and lowest peak RSS. The comparison covers one STEP geometry and one CPU. Other configurations remain unmeasured.

## IGES

The inch-unit IGES fixture describes the same frustum with six separate trimmed faces. After conversion to millimetres, the four corners of each IGES face agree with the corresponding STEP corners within 1.73 × 10⁻⁸ mm. OCC measures a sewn volume of 111.99999933 mm³. The driver checks the IGES SHA-256 before launching workers. Both raw Gmsh imports failed before meshing because they produced zero volumes. [Raw import records](../2026-11-30/frustum-iges-raw.json)

The mapped and polyhedral routes sew the faces with OCCT at 10⁻⁵ mm and retain imported face order through OCCT's modification map. The worker times the sewing operation. Gmsh uses the same tolerance with sewing and solid creation enabled and degenerate, small-edge and small-face repairs disabled. Sewing swaps tags 2 and 3. The worker matches each repaired face to a unique original face by its centroid and includes this step in its repair time. Both timings are included in mesh generation. After the solve, the geometry audit compares triangles bearing each solver label against the original trimmed IGES face in both directions. The solver uses the same boundary displacement, material, load and error limits as the STEP study.

```sh
qrun -l 'Check raw IGES frustum imports' --progress report --interrupt restart --check-start --wait python -m tools.cad_tetrahedron --format frustum-iges-raw --route gmsh-delaunay gmsh-hxt --divisions 12 --repeats 1 --output benchmarks/cad/2026-11-30/frustum-iges-raw.json
qrun -l 'Solve rotated IGES frustum at matched elasticity error' --progress report --interrupt restart --check-start --wait python -m tools.cad_tetrahedron --format frustum-iges --route mapped polyhedral gmsh-delaunay gmsh-hxt --divisions 4 6 8 10 12 --repeats 3 --output benchmarks/cad/2026-11-30/frustum-iges-elasticity.json
```

All 60 repaired meshes passed the geometry checks. The largest sampled two-sided boundary distance was 9.75e-08 mm and the largest relative volume error was 4.97e-09. 27 runs met both elasticity limits. The table gives medians at the fastest spacing that passed all three repeats on the Ryzen 7 7730U. OMEN, Lenovo, G3 and MacBook results are pending. [Run records](../2026-11-30/frustum-iges-elasticity.json)

| Route | Spacing (mm) | Tet4 | Free DOFs | L² error | Energy error | Repair (ms) | Mesh + assembly + solve (ms) | Cold total (ms) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mapped | 0.6 | 4320 | 1512 | 2.68% | 18.77% | 0.72 | 61.3 | 695 | 381 |
| gmsh-delaunay | 0.6 | 2906 | 651 | 2.67% | 19.52% | 2.57 | 84.0 | 242 | 115 |
| gmsh-hxt | 0.5 | 4212 | 1014 | 2.15% | 17.56% | 2.62 | 87.1 | 234 | 126 |
| polyhedral | 1 | 2572 | 597 | 2.63% | 17.13% | 0.66 | 87.4 | 713 | 372 |

## Planar Tet10 elasticity, 2026-12-01

The mapped and polyhedral routes support `order=2` on their admitted solids. Each Tet10 and Tri6 uses the same midside node wherever it shares an edge. Elevation takes the midpoint in physical coordinates after clipping or mapping. Original face indices and corner positions carry through to the solver.

The comparison uses the sinusoidal displacement, body force, material and Dirichlet conditions above. Gmsh Delaunay supplies the external Tet4 and Tet10 controls. Tet10 uses the 14-point Keast rule for stiffness and load. Both orders use 64-point quadrature for the relative displacement and energy errors. The solver constrains all nodes of each tagged face, including midside nodes. The limits are 5% displacement error and 20% energy error. Each worker has 120 s, 2 GiB RSS and a 100,000-cell budget.

For each Tet10 mesh the audit reconstructs the complete exterior and checks that every edge has one midside node throughout Tet10 and Tri6 connectivity. It measures the largest midside offset from the geometric midpoint before applying the two-sided trimmed-face audit to the corner mesh. Assembly integrates each quadratic cell volume and bounds the Jacobian determinant over the whole reference cell. Separate VTKHDF readback tests check the original IGES and STEP face tags, surface connectivity, point masks and face areas.

Replay from the repository root with the CAD and solver dependencies installed.

```sh
qrun -l 'Repeat planar elasticity at both orders' --progress report --interrupt restart --check-start -- \
  python -m tools.cad_tetrahedron --format frustum-step frustum-iges step \
  --route mapped mapped-tet10 polyhedral polyhedral-tet10 gmsh-delaunay gmsh-delaunay-tet10 \
  --divisions 4 6 --repeats 3 --output benchmarks/cad/frustum/2026-12-01-planar-orders.json
```

At 1.5 mm spacing on frustum STEP, mapped Tet10 met both targets in 43.6 ms. Gmsh Tet10 took 51.2 ms and used 103 MiB through the solve, compared with 359 MiB for mapped Tet10. Polyhedral Tet10 had the smallest energy error (2.53%) and took 125.0 ms. All three Tet4 routes missed the energy target at this spacing. The earlier, finer STEP sweep reached the same targets with mapped Tet4 in 60.2 ms at 0.6 mm and polyhedral Tet4 in 88.7 ms at 1.0 mm.

The table gives medians of three fresh workers at 1.5 mm on the Ryzen 7 7730U. Each route uses its own mesh at the requested spacing. Total time covers mesh generation, assembly and solve. RSS covers the worker through the solve. The run records also include cold totals, errors at 1.0 mm, face distances by original label and cell quality distributions. [Run records and configuration](2026-12-01-planar-orders.json)

| Fixture | Route | Cells | Nodes | Free DOFs | L² (%) | Energy (%) | Mesh (ms) | Assemble (ms) | Solve (ms) | Total (ms) | RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Frustum STEP | Mapped Tet4 | 288 | 100 | 54 | 15.72 | 46.64 | 15.3 | 3.5 | 1.5 | 20.2 | 352 |
| Frustum STEP | Mapped Tet10 | 288 | 567 | 735 | 1.04 | 7.33 | 15.3 | 23.1 | 5.2 | 43.6 | 359 |
| Frustum STEP | Polyhedral Tet4 | 1,006 | 365 | 171 | 5.76 | 25.24 | 32.8 | 11.2 | 1.8 | 45.7 | 362 |
| Frustum STEP | Polyhedral Tet10 | 1,006 | 2,041 | 2,445 | 0.24 | 2.53 | 33.9 | 77.6 | 13.5 | 125.0 | 378 |
| Frustum STEP | Gmsh Tet4 | 306 | 115 | 18 | 13.88 | 43.56 | 16.4 | 3.9 | 1.3 | 21.6 | 96 |
| Frustum STEP | Gmsh Tet10 | 306 | 642 | 636 | 1.01 | 6.77 | 19.6 | 27.0 | 4.6 | 51.2 | 103 |
| Frustum IGES | Mapped Tet4 | 288 | 100 | 54 | 15.72 | 46.64 | 15.2 | 3.5 | 1.7 | 20.0 | 351 |
| Frustum IGES | Mapped Tet10 | 288 | 567 | 735 | 1.04 | 7.33 | 14.7 | 23.6 | 5.2 | 43.0 | 358 |
| Frustum IGES | Polyhedral Tet4 | 1,005 | 365 | 171 | 5.76 | 25.21 | 31.6 | 11.3 | 1.8 | 44.9 | 361 |
| Frustum IGES | Polyhedral Tet10 | 1,005 | 2,040 | 2,442 | 0.24 | 2.53 | 33.6 | 75.7 | 12.3 | 123.5 | 378 |
| Frustum IGES | Gmsh Tet4 | 298 | 114 | 15 | 14.61 | 42.88 | 14.2 | 3.9 | 1.3 | 19.4 | 96 |
| Frustum IGES | Gmsh Tet10 | 298 | 632 | 606 | 1.05 | 6.82 | 16.1 | 24.4 | 3.9 | 44.7 | 103 |
| Tetrahedron STEP | Polyhedral Tet4 | 252 | 109 | 33 | 7.72 | 27.30 | 18.3 | 3.5 | 1.3 | 22.8 | 356 |
| Tetrahedron STEP | Polyhedral Tet10 | 252 | 565 | 537 | 0.51 | 2.62 | 17.1 | 20.9 | 3.2 | 41.0 | 362 |
| Tetrahedron STEP | Gmsh Tet10 | 107 | 263 | 171 | 2.01 | 6.42 | 12.0 | 9.6 | 2.6 | 24.1 | 98 |

Of 108 attempts, 57 met both field targets and 36 missed at least one. All 48 supported Tet10 attempts passed, including the polyhedral and Gmsh tetrahedral holdout runs. The mapped route rejected the four-face holdout at both orders in 12 attempts. Three coarse Gmsh Tet4 holdout runs had zero free DOFs. All workers stayed within budget.

Across the quadratic meshes, the maximum sampled two-sided corner-mesh distance was 9.75 × 10⁻⁸ mm. The largest displacement of a midside node from its edge midpoint was 7.58 × 10⁻⁸ mm across Gmsh and Meshers. The minimum ratio of smallest to largest quadrature-point Jacobian determinant within any cell was 0.99999963 or higher. The largest relative corner-volume error was 4.97 × 10⁻⁹. OMEN, Lenovo, G3 and MacBook results are pending.

## Mapped grid temporaries at 0.2 mm

A profile of public mapped generation on the distorted STEP holdout attributed
40 ms to linear connectivity and diagnostics, including 11 ms in the determinant
and 16 ms in the six edge-length reductions. The baseline gathered all four
vertices of every tetrahedron at once. The revised path fills the final
connectivity one permutation at a time and measures volume and quality on that
block. It retains the pivoted determinant for the inversion check.

The table reports median mesh generation time in milliseconds across three
calls per fresh worker, with dependencies imported before timing. Each column
uses the same STEP geometry and nominal size. Gmsh 4.15.2 Delaunay produced
65,062 frustum cells and 50,313 holdout cells, compared with 103,500 and
84,942 for the mapped route. These timings measure generation at fixed spacing.
There was no solver run.

| Fixture | Order | Baseline | Block arrays | Gmsh |
|---|---:|---:|---:|---:|
| Frustum | 1 | 59.5 | 37.2 | 736.7 |
| Frustum | 2 | 106.5 | 94.4 | 1242.6 |
| Distorted | 1 | 47.4 | 35.9 | 577.2 |
| Distorted | 2 | 89.5 | 74.8 | 958.6 |

Tet4 peak worker RSS fell by 15.2 MiB on the frustum and 12.9 MiB on the
holdout. Tet10 RSS changed by less than 0.1 MiB. Gmsh used 119 to 145 MiB.
SHA-256 digests of the points, cells, surface, face tags and node masks matched
the pinned baseline at both orders. Independent signed determinants and
quality reductions on the returned Tet4 meshes checked all cells.

The faster scalar triple product prototype used a different determinant
evaluation for nearly singular cells. Its numerical behavior on those inputs
remains unverified, so the shipped path keeps the original determinant.
The raw records call that prototype `candidate`. The patch reproduces its
determinant expression on the shipped block path.
[Measurements and configuration](2026-12-01-mapped-blocks.json) ·
[Rejected determinant change](triple-product.patch) · [Holdout STEP](distorted.step)

To repeat a mapped measurement on either checkout, install its release build,
set OpenBLAS, OpenMP and Rayon to one thread, and run the following command
from the repository root in the shared queue. Substitute the fixture and
element order to replay the other rows. The Gmsh controls use
`tools.cad_benchmark._gmsh_arrays` with `gmsh-delaunay` and
`demos.solver.cad_tube_quadratic.gmsh_quadratic` at the same size, with the
checked-in single-thread settings and no repair. Other hosts remain unmeasured.

```sh
python -m timeit -n 1 -r 3 -v -s 'import meshers, meshers._cad_polyhedral' \
  "meshers.generate_cad('benchmarks/cad/frustum/distorted.step', method='mapped', size=0.2, order=1, max_tetrahedra=500000)"
```

## Mapped Hex8 elasticity, 2026-12-01

Use `method="mapped-hex8"` to keep each mapped block as a trilinear cell. Each cell's Jacobian determinant is triquadratic on the reference cube. The generator converts its 27 tensor-product samples to Bernstein coefficients, requires every coefficient to be positive, and integrates their mean for signed volume. This sufficient test can reject a valid cell when the coefficients straddle zero.

The solver reads the Hex8 and tagged Quad4 VTKHDF files. It checks VTK cell types, coordinates, connectivity, face tags and integrated volumes, then compares the scikit-fem exterior with the exported quads. It applies the manufactured displacement on all six faces and uses the same load, material and CG reduction as the Tet4 study. Hex8 assembly uses two Gauss points per axis. The error integral uses four per axis. The trimmed-face distance audit splits planar quads into triangles for sampling in both directions. The largest sampled distance across 36 runs was below 8 × 10⁻⁸ mm. Eighteen runs met the 5% displacement and 20% energy limits. All three fixtures missed at 1.5 and 1 mm and passed at 0.75 and 0.6 mm. [Measurements and configuration](2026-12-01-hex8.json)

| Fixture at 0.75 mm | Cells | Nodes | Free DOFs | L² error | Energy error | Mesh (ms) | Assemble (ms) | Solve (ms) | Total (ms) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Frustum STEP | 336 | 504 | 630 | 3.72% | 17.70% | 13.0 | 85.4 | 3.8 | 101.9 | 429 |
| Frustum IGES | 336 | 504 | 630 | 3.72% | 17.70% | 13.4 | 94.0 | 3.9 | 111.3 | 428 |
| Distorted STEP holdout | 324 | 500 | 576 | 3.70% | 16.43% | 15.0 | 93.5 | 3.8 | 113.1 | 429 |

At 0.75 mm, VTK's per-cell scaled Jacobian had minimum, fifth percentile, median and maximum of 0.743, 0.781, 0.900 and 0.985 on both frustum exports. The distorted holdout gave 0.680, 0.696, 0.790 and 0.902. These sampled shape scores supplement the whole-cell determinant bound. The signed volumes were 112.000000 mm³ on the frustum and 85.000000 mm³ on the holdout to six decimal places.

The entries are three-run medians on the Ryzen 7 7730U. Each total sums mesh, assembly and solve time within a worker before taking the median. Export, readback, exterior verification, imports and post-solve audits are excluded from that time. Peak RSS includes imported libraries and readback. The same-host controls above met the same two accuracy limits in 60.2/61.3 ms for mapped Tet4, 43.6/43.0 ms for mapped Tet10 and 51.2/44.7 ms for Gmsh Delaunay Tet10 (STEP/IGES). Hex8 used fewer free DOFs than mapped Tet4 (1,512) or mapped Tet10 (735). Its scikit-fem assembly took longer. The timings include differences between assembly implementations. OMEN, Lenovo, G3 and MacBook runs remain pending.

To replay, install the CAD, VTK and solver dependencies, scikit-fem 12.0.2 and meshio 5.3.5. Run from the repository root with the root on the Python import path.

```sh
qrun -l 'Repeat mapped Hex8 elasticity' --progress report --interrupt restart --check-start --wait -- python demos/solver/cad_hex8.py benchmarks/cad/frustum/2026-12-01-hex8.json
```

## Direct Gmsh transfinite Hex8 reference, 2026-12-01

Gmsh 4.15.2 meshed the imported STEP solid directly for both the rotated frustum and the distorted holdout. The IGES import produced six faces and zero solids. Sewing at 10⁻⁵ mm produced one solid. Matching face centroids restored original tags 2 and 3 after Gmsh interchanged them. The other four tags retained their numbers. Mesh time includes CAD import, any sewing and relabeling, and the whole-cell Jacobian check.

Each group of four opposite CAD edges uses the ceiling of its mean length divided by the requested spacing. Gmsh applies transfinite constraints to the curves, six surfaces, and volume, with recombination on every surface. The reference checks the winding of every boundary quad against the center of the convex solid. All Gmsh quads pointed outward as generated. Every cell had a positive Bernstein lower bound. The common solver checked each cell's signed volume against scikit-fem quadrature on the exported coordinates. The raw records include VTK scaled Jacobian percentiles and sampled distances in both directions for each original face.

Both routes ran the Q1 elasticity problem above in fresh processes, with three repeats at each of four spacings per fixture. Each route met both error limits in 18 of 36 runs. The 1.5 and 1 mm cases missed the limits on all fixtures. At 0.75 mm, the coarsest passing spacing, the routes had the same cells, free DOFs, and errors to the precision shown in the mapped Hex8 table.

The table reports three-run medians on the Ryzen 7 7730U. Each combined time sums mesh, assembly, and solve inside one worker. Fresh-process time includes startup, export, readback, verification, and shutdown. RSS is the high-water mark through the final audit. [Gmsh runs](2026-12-01-gmsh-hex8.json) · [Mapped controls](2026-12-01-mapped-hex8-control.json)

| Fixture | Route | Mesh (ms) | Assemble (ms) | Solve (ms) | Combined (ms) | Fresh process (s) | RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|---:|
| frustum.step | Mapped | 14.00 | 93.96 | 3.95 | 112.04 | 1.48 | 457.63 |
| frustum.step | Gmsh | 12.72 | 94.88 | 4.23 | 111.55 | 1.50 | 484.17 |
| frustum.iges | Mapped | 11.99 | 88.33 | 3.92 | 104.73 | 1.46 | 456.72 |
| frustum.iges | Gmsh | 13.36 | 86.90 | 3.57 | 103.74 | 1.49 | 483.66 |
| distorted.step | Mapped | 13.11 | 83.01 | 3.34 | 99.44 | 1.44 | 456.32 |
| distorted.step | Gmsh | 12.86 | 92.37 | 3.76 | 111.24 | 1.50 | 482.94 |

Across the Gmsh sweep, the maximum sampled two-sided boundary distance was 7.76 × 10⁻⁸ mm. OMEN, Lenovo, G3, and MacBook results remain pending. To replay either route from the repository root, use the same Python environment as the mapped study.

```sh
qrun -l 'Gmsh Hex8 elasticity' --progress report --interrupt restart --check-start --wait -- python demos/solver/cad_hex8.py benchmarks/cad/frustum/2026-12-01-gmsh-hex8.json gmsh
qrun -l 'Mapped Hex8 control' --progress report --interrupt restart --check-start --wait -- python demos/solver/cad_hex8.py benchmarks/cad/frustum/2026-12-01-mapped-hex8-control.json mapped
```
