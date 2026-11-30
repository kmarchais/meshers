# Thick-cylinder pressure test

A straight tube with a 3 mm bore radius, 5 mm outer radius and 4 mm length carries 1 MPa of internal pressure. The outer wall is free. Both end caps have zero axial displacement. Three additional in-plane constraints remove rigid motion. The material has Young's modulus 1000 MPa and Poisson's ratio 0.25. The small-strain, three-dimensional Tet4 solve uses the imported face tags.

The plane-strain Lamé solution gives 0.521308 mm³ for the first-order change in bore volume. A setting qualifies when all three replicates meet 1% bore expansion error, an absolute equilibrium residual of at most 10⁻⁸ N, 0.1 mm sampled two-sided boundary distance and 1% signed-volume error. The geometry audit also checks face labels, connectivity and orientation.

## STEP results on the Ryzen 7 7730U

The table takes the fastest qualifying setting tested for each route across three spacing sweeps. Times are medians of three fresh processes. The meshing clock starts after the Python backend loads. FEA time includes boundary checks, assembly, CG, residual evaluation and integration of the bore displacement. The last time column adds the cost of loading the meshing backend. All times exclude importing the common solver libraries and the independent geometry audit.

| Route | Spacing (mm) | Tet4 | Bore error | File to mesh (s) | Mesh and FEA (s) | Including backend load (s) | Peak through solve (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gmsh Delaunay | 0.33 | 27,574 | 0.956% | 0.403 | 0.970 | 1.007 | 230 |
| Gmsh HXT | 0.32 | 26,820 | 0.968% | 0.189 | 0.751 | 0.788 | 223 |
| Gmsh layered extrusion | 0.35 | 36,792 | 0.953% | 0.130 | 0.868 | 0.906 | 273 |
| Meshers prism | 0.40 | 33,090 | 0.952% | 0.012 | 0.710 | 1.225 | 512 |
| Meshers annular | 0.40 | 23,700 | 0.983% | 0.010 | 0.422 | 0.949 | 466 |

Aligning rows of nodes with the two cylindrical walls reduced the Meshers solve workload by 9,390 tetrahedra at the same requested spacing. HXT gave the shortest time when backend load was included and used the least memory. The annular setting uses the CAD seam locations and requires concentric cylindrical walls. The other Meshers setting accepts general right prisms with planar and cylindrical walls.

The [first sweep](tube-step-accuracy.json) covers five spacings from 1 to 0.32 mm. The [refined sweep](tube-step-refined.json) covers 0.40, 0.39, 0.34 and 0.33 mm, including the annular route. The [Gmsh layered extrusion study](tube-step-gmsh-sweep.json) supplies the cap plane and sweep direction and includes the extrusion and face-tag mapping in the generation timer. It misses the pressure target at 0.37 mm (1.078%) and reaches it at 0.35 mm (0.953%). Each JSON records CPU, RAM, OS, numerical settings, source revision, installed implementation hashes, assembly and solve times, free degrees of freedom and all failed accuracy targets.

```sh
python -m tools.cad_benchmark --case tube --format step --tube-fea \
  --route gmsh-delaunay gmsh-hxt meshers meshers-annular \
  --size 0.4 0.39 0.34 0.33 --repeats 3 --output tube-step-refined.json
```


## IGES results on the Ryzen 7 7730U

All five routes read the same manifold solid B-rep IGES file. The eight spacings used the same pressure, boundary conditions and acceptance criteria as the STEP study. All 120 meshes passed the connectivity and label checks. Of those, 78 met the bore expansion tolerance. The [complete IGES study](tube-iges-accuracy.json) retains every trial.

| Route | Spacing (mm) | Tet4 | Free DOFs | Bore error | File to mesh (s) | Mesh and FEA (s) | Including backend load (s) | Peak through solve (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gmsh Delaunay | 0.33 | 27,723 | 17,294 | 0.960% | 0.414 | 0.988 | 1.025 | 230 |
| Gmsh HXT | 0.32 | 26,820 | 17,265 | 0.968% | 0.190 | 0.766 | 0.803 | 223 |
| Gmsh layered extrusion | 0.35 | 36,792 | 21,568 | 0.953% | 0.130 | 0.879 | 0.917 | 271 |
| Meshers prism | 0.40 | 33,090 | 19,062 | 0.952% | 0.014 | 0.725 | 1.326 | 511 |
| Meshers annular | 0.40 | 23,700 | 14,691 | 0.983% | 0.010 | 0.427 | 0.954 | 464 |

```sh
python -m tools.cad_benchmark --case tube --format iges --tube-fea \
  --route gmsh-hxt meshers-annular gmsh-sweep meshers gmsh-delaunay \
  --size 0.4 0.39 0.37 0.35 0.34 0.33 0.32 0.30 --repeats 3 --output tube-iges-accuracy.json
```

## Quadratic pressure comparison on the Ryzen 7 7730U

Both routes used isoparametric Tet10 elasticity, curved Tri6 bore pressure and the same Lamé reference as the Tet4 study. All 24 trials met the 1% bore expansion, equilibrium, 1% volume and 0.1 mm sampled distance targets. Each trial checked the whole-cell Jacobian bound, the correspondence between boundary and volume midside nodes, and agreement between pressure work and the independently integrated change in bore volume.

| Route | Spacing (mm) | Tet10 | Free DOFs | Bore error | STEP mesh and FEA (s) | IGES mesh and FEA (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers annular | 2.0 | 288 | 1,869 | 0.411% | 0.0683 | 0.0659 |
| Gmsh Delaunay | 2.0 | 231 | 1,402 | 0.495% | 0.0572 | 0.0568 |
| Meshers annular | 1.5 | 864 | 4,557 | 0.056% | 0.1756 | 0.1833 |
| Gmsh Delaunay | 1.5 | 456 | 2,677 | 0.373% | 0.1093 | 0.1084 |

Times are medians of three fresh single-threaded processes per route, spacing and format. The clock starts after backend import and excludes the independent boundary distance audit. That audit samples each curved Tri6 as 16 planar facets and measures both directions against the same analytic probes used in the Tet4 study. Assembly uses 14-point volume quadrature and the pressure load uses six-point surface quadrature. Other hardware configurations remain pending. [Per-trial results and configuration](tube-quadratic.json)

To replay one sample from the repository root, set the thread limits recorded in the JSON and run:

```sh
python -m demos.solver.cad_tube_quadratic --route meshers-annular --format step --size 2 --output tube-sample.json
```
