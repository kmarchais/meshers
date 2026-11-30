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
