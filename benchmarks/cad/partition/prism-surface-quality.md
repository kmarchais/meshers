# Triangle quality on the notched prism

On the rotated IGES plate, the original prism put a 0.39 mm rim segment beside a 1.33 mm axial interval. Every triangle on the semicylindrical notch scored 0.468. The graded prism adapts axial intervals to nearby cap edges, staggers the columns, and relaxes the cap and wall triangles. With the original rim sampling, the fifth percentile of the entire exterior rose to 0.856. Allowing 0.06 mm chord sag gave the same fifth percentile with 749 tetrahedra. Tuned Gmsh scored 0.895 with 1,144 tetrahedra.

![Exterior triangle quality on the release IGES mesh. The original prism has thin triangles along the notch. The graded prism and Gmsh give that wall more nearly equilateral triangles.](2026-12-03-prism-surface-quality.png)

The [linear Tet4 comparison](prism-tet4-quality.md) measures the lattice prism on the same bending problem.

## Surface and volume quality

Each row uses the same 12 × 8 × 4 mm CAD solid and the same curved Tet10 bending problem. Triangle quality is the normalized MMG measure, $4\sqrt{3}A / \sum_e |e|^2$. A score of one denotes an equilateral triangle. The table scores the three corners of every solver-read exterior Tri6. It gives each triangle equal weight. The Tet10 column scores its four corners with the normalized MMG tetrahedron measure.

| Release IGES setting | Tri6 | Tet10 | Nodes | Free DOFs | Triangle min | Triangle p05 | Triangle median | Tet p05 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Meshers prism, 2 mm, three layers | 460 | 1,206 | 2,107 | 5,943 | 0.468 | 0.468 | 0.849 | 0.273 |
| Meshers graded prism, 2 mm, original rim sampling | 626 | 1,939 | 3,263 | 9,519 | 0.785 | 0.856 | 0.969 | 0.654 |
| Meshers graded prism, 2 mm, 0.06 mm sag | 320 | 749 | 1,352 | 3,786 | 0.793 | 0.856 | 0.961 | 0.638 |
| Gmsh, 2 mm bulk, 0.65 mm at the wall | 616 | 1,144 | 2,175 | 6,096 | 0.754 | 0.895 | 0.974 | 0.452 |
| Gmsh, uniform 1.1 mm | 870 | 1,824 | 3,344 | 8,862 | 0.800 | 0.921 | 0.983 | 0.489 |

Splitting each returned Tri6 at its three physical midside nodes gave minimum, p05 and median scores of 0.790, 0.856 and 0.961 for the 0.06 mm graded mesh. The corresponding tuned Gmsh scores were 0.754, 0.895 and 0.974. Each mesh also passed an independent whole-cell Bernstein bound on its curved tetrahedral Jacobians.

## Cost at the same bending tolerances

The left end is clamped. The prescribed displacement rotates the right end by 3 mrad. The material has $E=1000$ MPa and $\nu=0$. Both elastic energy and the thickness-weighted hoop stress on the notch wall must agree with the independent curved-hexahedron reference within 2%, including its refinement allowance. The geometry limits are 0.1% signed volume error and 0.01 mm sampled boundary distance in each direction. The solver reads all eight original face IDs from VTKHDF. [Load, reference and geometry checks](notch-bending.md)

| Release IGES setting | Generation ms | Assembly ms | Solve ms | Audited total ms | Worker peak MiB | Energy discrepancy | Wall-stress discrepancy |
|---|---:|---:|---:|---:|---:|---:|---:|
| Meshers prism | 8.4 | 73.1 | 183.6 | 442.8 | 484 | 0.208% | 1.495% |
| Meshers graded prism, original rim | 12.5 | 108.3 | 924.4 | 1,237.4 | 560 | 0.225% | 1.036% |
| Meshers graded prism, 0.06 mm sag | 10.5 | 43.9 | 66.1 | 292.8 | 464 | 0.276% | 1.718% |
| Gmsh, local built-in sizing field | 43.7 | 71.0 | 181.3 | 485.1 | 502 | 0.304% | 1.565% |
| Gmsh, local Python size callback | 111.0 | 67.6 | 172.8 | 533.4 | 502 | 0.304% | 1.565% |
| Gmsh, uniform 1.1 mm | 51.7 | 102.8 | 567.8 | 907.2 | 551 | 0.109% | 1.862% |

Generation includes CAD import, meshing, quadratic elevation and extracting the arrays. Both Python bindings were loaded before the timer. The audited total also includes boundary reconstruction, VTKHDF readback, geometry and quality checks, assembly and solve. Each time is a median of three fresh workers. Gmsh 4.15.2 used Frontal-Delaunay surfaces and Delaunay tetrahedra with optimization enabled. Both local sizing controls request a linear transition from 0.65 to 2 mm over 3 mm outward from the notch.

The release screen tested eight rim settings on STEP and IGES. A sag of 0.06 mm gave the fewest cells among settings that passed both imports. The 0.03 and 0.04 mm settings missed the stress limit on STEP. At 0.1 mm both formats missed. The 0.06 mm setting then passed on the independent rotation and the original plate in both formats. Across all six exchanges it used 717–749 tetrahedra and 3,648–3,786 free DOFs. Worst energy discrepancy was 0.289%, worst wall-stress discrepancy was 1.797%, and worst sampled boundary distance was 0.000216 mm.

Across the six exchanges, graded meshing took 10.3–11.8 ms. Gmsh with its built-in local sizing field took 43.7–57.6 ms and reached triangle p05 of 0.894–0.904. Uniform Gmsh reached 0.920–0.921. The graded mesh had the higher tetrahedron p05 on all six. Timings cover one AMD Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB usable RAM running Linux x86-64. The other four configurations are pending. [Per-tag quality, configuration, 16 screen outcomes and 108 repeat workers](2026-12-03-prism-surface-quality.json)

## Plate with a through-bore

Moving the circular cut into the plate gives a complete bore and seven boundary tags. The transfer test used the two graded settings selected on the notch. Under uniform transverse extension, the weighted bore stress must agree with the plane-elasticity reference within 2%, including its 0.043% refinement allowance. Both formats reproduced the same triangle scores and cell counts. Times shown are the three-worker IGES medians.

| Through-bore setting | Tri6 | Tet10 | Triangle min | Triangle p05 | Triangle median | Generation ms | Audited total s | Stress discrepancy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Original prism | 652 | 1,746 | 0.433 | 0.468 | 0.815 | 8.1 | 0.647 | 0.314% |
| Graded prism, original rim | 900 | 3,030 | 0.763 | 0.856 | 0.981 | 15.2 | 2.357 | 0.276% |
| Graded prism, 0.06 mm sag | 364 | 779 | 0.618 | 0.856 | 0.959 | 9.6 | 0.299 | **2.476%** |
| Gmsh, local built-in sizing field | 936 | 1,920 | 0.771 | 0.893 | 0.976 | 58.6 | 1.210 | 0.859% |

The coarser graded mesh missed the stress limit in all six workers. Keeping the original rim resolution passed on both formats and meshed faster than Gmsh. Its larger stiffness system took longer to solve. [Through-bore load and reference measurements](../corpus/2026-12-01-plate-bore.json)

## Replay

Use the CAD and solver environment from the bending study. Generate the independent rotation into a scratch directory with the instructions in the fine-notch study. From the repository root, set `HOLDOUT_FIXTURES` to that directory, then run the screen and comparison. [Independent rotation parameters](../2026-12-01/sweep-rss/fine-notch.md)

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
qrun -l 'Notch rim screen' --progress report --interrupt restart --check-start 5 -- python demos/solver/cad_prism_surface_quality.py "$HOLDOUT_FIXTURES" screen.json --screen
qrun -l 'Notch surface quality' --progress report --interrupt restart --check-start 5 -- python demos/solver/cad_prism_surface_quality.py "$HOLDOUT_FIXTURES" comparison.json
qrun -l 'Through-bore transfer' --progress report --interrupt restart --check-start 5 -- python demos/solver/cad_prism_surface_quality.py "$HOLDOUT_FIXTURES" bore.json --bore --settings 0 1 2 4
```

The archived measurements used one batch for the original prism, both graded settings and the Gmsh callback. A second batch measured the two Gmsh controls that use built-in sizing. The replay rotates the order of the selected settings. Use `--settings 0 1 2 3` and `--settings 4 5` to repeat the two batches separately.
