# Elasticity on the rotated STEP frustum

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
