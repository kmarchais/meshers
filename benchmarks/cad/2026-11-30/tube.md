# Thick-cylinder pressure test

A straight tube with a 3 mm bore radius, 5 mm outer radius and 4 mm length carries 1 MPa of internal pressure. The outer wall is free. Both end caps have zero axial displacement. Three additional in-plane constraints remove rigid motion. The material has Young's modulus 1000 MPa and Poisson's ratio 0.25. The small-strain, three-dimensional Tet4 solve uses the imported face tags.

The plane-strain Lamé solution gives 0.521308 mm³ for the first-order change in bore volume. A setting qualifies when all three replicates meet 1% bore expansion error, an absolute equilibrium residual of at most 10⁻⁸ N, 0.1 mm sampled two-sided boundary distance and 1% signed-volume error. The geometry audit also checks face labels, connectivity and orientation.

## STEP results on the Ryzen 7 7730U

The table takes the fastest qualifying setting tested for each route across two spacing sweeps. Times are medians of three fresh processes. The meshing clock starts after the Python backend loads. FEA time includes boundary checks, assembly, CG, residual evaluation and integration of the bore displacement. The last time column adds the cost of loading the meshing backend. All times exclude importing the common solver libraries and the independent geometry audit.

| Route | Spacing (mm) | Tet4 | Bore error | File to mesh (s) | Mesh and FEA (s) | Including backend load (s) | Peak through solve (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gmsh Delaunay | 0.33 | 27,574 | 0.956% | 0.403 | 0.970 | 1.007 | 230 |
| Gmsh HXT | 0.32 | 26,820 | 0.968% | 0.189 | 0.751 | 0.788 | 223 |
| Meshers prism | 0.40 | 33,090 | 0.952% | 0.012 | 0.710 | 1.225 | 512 |
| Meshers annular | 0.40 | 23,700 | 0.983% | 0.010 | 0.422 | 0.949 | 466 |

Aligning rows of nodes with the two cylindrical walls reduced the Meshers solve workload by 9,390 tetrahedra at the same requested spacing. HXT gave the shortest time when backend load was included and used the least memory. The annular setting uses the CAD seam locations and requires concentric cylindrical walls. The other Meshers setting accepts general right prisms with planar and cylindrical walls.

The [first sweep](tube-step-accuracy.json) covers five spacings from 1 to 0.32 mm. The [refined sweep](tube-step-refined.json) covers 0.40, 0.39, 0.34 and 0.33 mm, including the annular route. Each JSON records CPU, RAM, OS, numerical settings, source revision, installed implementation hashes, assembly and solve times, free degrees of freedom and all failed accuracy targets.

```sh
python -m tools.cad_benchmark --case tube --format step --tube-fea \
  --route gmsh-delaunay gmsh-hxt meshers meshers-annular \
  --size 0.4 0.39 0.34 0.33 --repeats 3 --output tube-step-refined.json
```
