# CAD meshing benchmark

The three default routes read the same STEP or IGES file and return linear tetrahedra with a triangle tag for each CAD face. Gmsh 4.15.2 uses its Open CASCADE reader and either Delaunay or HXT for the volume mesh. Meshers uses `generate_cad(path, size=h)`. Each worker verifies the input against the [pinned SHA-256 digests](fixtures/SHA256SUMS).

| Solid | Geometry in mm | Exact volume in mm³ |
| --- | --- | ---: |
| Box | 12 × 8 × 4, minimum corner at the origin | 384 |
| Tube | Radii 3 and 5, height 4, axis along z through the origin | 64π |
| Offset plate (holdout) | Same box with a through-bore of radius 1.5 centred at (4, 3) | 384 − 9π |

The [fixture generator](fixtures/generate.py) uses `cadquery-ocp-novtk==7.9.3.1.1` to write STEP AP214 and IGES manifold solid B-rep (entity 186). Each file contains one solid with millimetre units. All six imported face maps have been checked against the analytic face names in [metrics.py](metrics.py).

The [CAD generalization study](generalization/study.md) adds a thin ligament, oblique extrusion, rectilinear stair, enclosed cavity, blind bore, fillets and loft. It compares Tet4 accuracy at matched counts and the cost of reaching a common FEA target.

The [CAD feature benchmarks](features/README.md) test singular corners, a narrow bevel, intersecting bores and a thin perforated shell. They include remeshing from saved native and Gmsh tetrahedra.

The [CAD surface benchmark](surface/README.md) compares `generate_cad_surface` with Gmsh's surface mesher on 14 STEP solids. It measures distances to the exact B-rep in both directions, how far the edges between faces sit from the CAD curves, volume and triangle quality.

Two studies use independent solver references:

- For the notched plate in bending, Fedoo solves the candidate Tet4 meshes. A separately refined scikit-fem model with curved quadratic hexahedra supplies the reference energy and stress field. [Fedoo notch results and reference convergence](partition/notch-fedoo-edges.md)
- For the crossed bores, the timed solver uses the repository's Tet10 assembly and SciPy conjugate gradients. A separate scikit-fem P2 solve checks the free DOFs and global energy error on each selected mesh. The timings distinguish saved native seeds, fresh native seeds and direct Gmsh HXT. [Crossed-bore comparison and replay](features/reentrant-sizing.md#faster-crossed-bore-remeshing)

## Replay

From the repository root, use a Python environment with this branch's Meshers wheel, Gmsh 4.15.2, NumPy, SciPy and VTK. Windows workers also use psutil. On Linux, the Gmsh wheel needs the GLU runtime. The dated snapshot records the package versions and hashes of the installed Meshers implementation.

```sh
python -m tools.cad_benchmark --size 2 --output cad-smoke.json
```

For a geometry-error comparison, run several sizes and repeats in the shared compute queue. The command below uses three fresh processes per setting. The driver reverses the order of the routes on alternate repeats and checkpoints the output after each worker. The queue host must make `pueue_progress` importable.

```sh
qrun -l "Compare STEP and IGES at three mesh sizes" --progress report --check-start \
  python -m tools.cad_benchmark --size 2 1 0.5 --repeats 3 --output cad-comparison.json
```

Use `--case`, `--format` and `--route` to select runs. The default worker budget is 300 seconds including the audit. Missing HXT support, meshing errors, invalid meshes and timeouts stay in the results. The snapshot field `complete` means every requested run has a record.

Use `--chord-tolerance-mm` to set the maximum sag on circular profile edges in both meshers. The Gmsh reference fixes the number of segments on each circular CAD edge. Its surface algorithm also chooses nodes between the edges of an unstructured cylindrical wall. Check the measured wall distance. Use `--minimum-mmg-quality` to require every tetrahedron to meet a shape threshold in every repeat.

### Compare structured extrusions

Select `gmsh-sweep` and `meshers` to compare Gmsh's layered extrusion with the Rust prism mesher on the box, tube and offset plate. Run the tube separately to include the Rust annular mesher and the pressure solve.

```sh
python -m tools.cad_benchmark --route gmsh-sweep meshers --size 2 --output cad-sweeps.json
qrun -l "Compare tube sweeps at matched bore expansion error" --progress report --interrupt restart --check-start \
  python -m tools.cad_benchmark --case tube --format step --route gmsh-sweep meshers meshers-annular \
  --size 0.5 0.4 0.32 --repeats 3 --tube-fea --output tube-sweeps.json
```

The benchmark gives Gmsh the lower cap plane (`z = 0`) and the translation (4 mm along positive z) for all three fixtures. Meshers identifies the extrusion from the imported solid. Gmsh makes a fresh OCC import for each run, copies the actual trimmed cap with its holes, removes the original solid, and extrudes the copy. It uses surface algorithm 6, minimum and maximum size `h`, and `ceil(4 / h)` uniform layers with `recombine=False`. Gmsh splits the layers into Tet4s.

The benchmark checks the swept CAD volume against the imported volume. It matches each swept face to exactly one original tag by area, centre of mass and bounding box. The absolute tolerance is 10⁻⁶ in mm, mm² or mm³ for each quantity. These descriptors distinguish the faces of the pinned fixtures. The import-to-array timer includes copying the cap, extrusion, CAD matching, meshing and tag transfer. The independent geometry audit runs afterward.

With `--tube-fea`, the solver checks the bore, outer wall and two caps on the same returned arrays and applies 1 MPa to the bore. Compare `fastest_setting_meeting_geometry_and_fea` for the fastest tested median mesh-plus-solve time that meets both geometry targets and the 1% bore expansion target on every repeat. Equal requested spacing can produce different element counts and solution errors.

## Measurements

- The fixed-size table compares the same requested spacing. Each mesher chooses its connectivity and node count. Gmsh uses Frontal-Delaunay on the surface, fixes minimum and maximum size to the request, enables its default tetrahedron optimization, disables Netgen optimization and uses seed 1. Each worker uses one numerical thread.
- Each worker returns arrays of nodes, Tet4 cells, Tri3 boundary facets and their original 1-based face tags. The clock for `import_to_array_seconds` starts with the CAD libraries loaded and includes file reading, meshing and array extraction. Gmsh initialization and finalization are inside the interval. `backend_load_to_array_seconds` also includes the first Python and native backend imports. Peak process memory includes imports and stops before the audit. It uses peak RSS on Unix and peak working set on Windows.
- The audit checks every signed tetrahedron volume, interior face incidence and orientation, boundary connectivity and winding, boundary edge incidence, Euler characteristic and face-connected solid volume. It checks for coincident or unused nodes. The shape distributions include MMG quality and minimum and maximum dihedral angles per tetrahedron. A regular tetrahedron has MMG quality 1.
- The forward distance uses all vertices, edge midpoints and centroids of each triangle against its trimmed analytic CAD face. The reverse distance uses VTK closest points on triangles with the corresponding tag. Each flat rectangle has a 17 × 17 probe grid. Cylinders and annular caps use 128 azimuths and 17 axial or radial samples. Plate caps omit grid points in the bore and add 128 points on the rim. Both directions are sampled. Per-face areas, counts and a vertex-distance check on the labels help identify missing or swapped faces.
- The fixed-geometry-error table takes the fastest median among the tested sizes where every requested repeat passes topology and face-label checks, the sampled two-sided distance limit (default 0.1 mm), and the relative signed-volume error limit (default 1%). A null result means no tested setting qualified. The raw rows retain time, mesh quality and degrees of geometric error for each run. These tolerances measure geometry. A solver study needs its own load, boundary conditions and solution-error target.

## Native OCCT wheel and Gmsh HXT on the pressure tube, 2026-12-04

The annular method reads STEP and IGES through the Rust CAD crate and OCCT 7.9.2.
Each route generated linear tetrahedra for the same tube under 1 MPa internal pressure.
The fastest qualifying setting had to meet the 1% bore-expansion error against the
Lamé solution, the sampled 0.1 mm boundary-distance limit, and the 1% signed-volume
limit in all three repeats. Times include import, mesh generation, assembly and solve.
[Load, material, constraints and solver](../../demos/solver/cad_tube.py)

| Route | Spacing (mm) | Tet4s | Bore-expansion error | STEP median (s) | IGES median (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Meshers annular | 0.40 | 23,700 | 0.983% | 0.451 | 0.417 |
| Gmsh HXT | 0.32 | 26,820 | 0.968% | 0.767 | 0.740 |

At the same 0.32 mm spacing, HXT finished sooner on both formats. The native mesh
had 54,054 tetrahedra and a 0.537% error at that spacing. Both routes missed the
1% expansion target at 0.50 mm. The archive includes all 48 workers, mesh and FEA
timings, peak memory, geometry audits and the eleven implicit release controls.
Measurements used one numerical thread on an AMD Ryzen 7 7730U running x86-64 Linux.
[Configuration, runs and acceptance results](2026-12-04-native-occt.json)

```bash
qrun -l 'Compare native OCCT and HXT on the pressure tube' --progress report --interrupt restart --check-start 5 --wait -- \
  python -m tools.cad_benchmark --case tube --format step iges --route meshers-annular gmsh-hxt \
  --size 0.5 0.4 0.32 0.25 --repeats 3 --tube-fea --output tube-pressure.json
```

## Coarse smoke results, 2026-11-30

All 18 runs passed the orientation, topology and face-label checks at a requested spacing of 2 mm. The table gives STEP results. IGES matched the counts and the displayed geometric errors for each route. Each timing in the [Ryzen 7 7730U smoke snapshot](2026-11-30/linux-ryzen-7-7730u-smoke.json) comes from one process per setting.

| Solid | Route | Tetrahedra | Minimum MMG quality | Two-sided distance (mm) | Volume error (%) |
| --- | --- | ---: | ---: | ---: | ---: |
| Box | Gmsh Delaunay | 335 | 0.318 | 0 | 0 |
| Box | Gmsh HXT | 328 | 0.348 | 0 | 0 |
| Box | Meshers | 468 | 0.382 | 0 | 0 |
| Tube | Gmsh Delaunay | 231 | 0.299 | 0.1480 | 0.110 |
| Tube | Gmsh HXT | 230 | 0.365 | 0.1480 | 0.110 |
| Tube | Meshers | 576 | 0.324 | 0.0428 | 1.138 |
| Offset plate | Gmsh Delaunay | 444 | 0.284 | 0.1605 | 0.728 |
| Offset plate | Gmsh HXT | 426 | 0.238 | 0.1605 | 0.728 |
| Offset plate | Meshers | 1164 | 0.084 | 0.0128 | 0.090 |

At this spacing the tube misses one target on each route. Meshers misses the volume target. Both Gmsh routes miss the distance target. On the offset plate Meshers meets both geometry targets and has the lowest minimum cell quality of the three routes.


## Configuration coverage on November 30, 2026

The pressure and geometry snapshots record the CPU, logical processors, physical RAM, architecture, OS and library versions reported by the running process. Measurements used a single numerical thread in each backend.

| Configuration | CAD study |
| --- | --- |
| Ryzen 7 7730U, Linux x86-64, 16 logical processors, 30.25 GiB RAM | Source fixture geometry and matched-accuracy pressure studies on both formats. |
| Core Ultra 9 285K, Windows | Pending. |
| Core i7-12700H, Windows | Pending. |
| Core i7-10750H, Linux | Pending. |
| Apple M4, macOS | Pending. |

The Linux benchmark host has no authorized outbound compute link to the other four configurations.
