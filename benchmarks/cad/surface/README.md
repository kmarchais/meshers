# CAD surface benchmark

`meshers.generate_cad_surface` is compared with Gmsh's surface mesher on 14 STEP solids from this directory: the fixtures, the feature cases, four generalization solids and two corpus solids. Gmsh is the reference here; Meshers does not depend on it.

Both routes get the same target edge `h` and tolerance `0.05 h`. Each solid is meshed at `h` equal to 5 % and 2.5 % of its bounding-box diagonal, three times per route, with the route order alternating between repeats.

- Meshers uses its defaults: shortest edge `h / 20`, gradation 0.3, 10 passes.
- Gmsh 4.15.2 uses Frontal-Delaunay (`Mesh.Algorithm = 6`), sizes from `h / 20` to `h`, one thread and seed 1. `Mesh.MeshSizeFromCurvature` is set to `ceil(pi h / (4 tol))` segments per circle, which keeps its chord sag under the tolerance wherever the size cap does not bind.

## Audit

The audit measures both meshes the same way against the exact B-rep, using the Open CASCADE kernel inside Gmsh:

- **Mesh to CAD.** The vertices, centroids and edge midpoints of every triangle are projected onto the CAD face their tag maps to.
- **CAD to mesh.** The nodes of a Gmsh mesh eight times finer lie on the exact faces. Each node is measured against the nearest of the 32 triangles whose centroids are closest, which is an upper bound on its distance to the mesh.
- **Sharp edges.** The midpoint of every edge between two tags is measured against the CAD curves the two faces share.
- **Volume, topology and quality.** The signed volume is compared with the exact one. The surface must be closed with every edge wound once each way. The radius ratio is twice the inradius over the circumradius, so 1 means equilateral.

Tags are matched to CAD faces one to one by an assignment. The cost of a pair adds two 95th percentile distances: from the tag's centroids to the face, and from the tag's border vertices to the face's curves. Every distance is sampled at the points listed above. The timings cover `generate_cad_surface` for Meshers, which includes reading the STEP file and tessellating it. For Gmsh they cover `gmsh.model.mesh.generate(2)` after the import.

## Results, December 9, 2026

Meshers at commit `57c69f4a` (wheel 0.3.1 built from that commit with the release Open CASCADE 8.0.2 recipe), Gmsh 4.15.2, Python 3.11, Windows 10.0.26200 on an Intel Core Ultra 9 285K (24 logical CPUs, 63 GiB RAM). All 168 runs completed. The [snapshot](2026-12-09-windows.json) records every run, the hardware, the package versions and the script hash.

Each cell gives Meshers / Gmsh. Errors are in units of the tolerance. Times are medians of three runs, in seconds.

| Solid | Edge (mm) | Triangles | Max error / tol | Edge curve / tol | Worst quality | 1st percentile quality | Median s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| box | 0.748 | 1684 / 1730 | 0.00 / 0.00 | 0.00 / 0.00 | 0.22 / 0.84 | 0.60 / 0.88 | 0.08 / 0.04 |
| box | 0.374 | 6676 / 6368 | 0.00 / 0.00 | 0.00 / 0.00 | 0.28 / 0.81 | 0.72 / 0.91 | 0.34 / 0.11 |
| plate | 0.748 | 2734 / 2034 | 0.93 / 1.05 | 0.71 / 0.77 | 0.27 / 0.83 | 0.68 / 0.87 | 0.16 / 0.05 |
| plate | 0.374 | 7394 / 6858 | 1.01 / 0.85 | 0.61 / 0.58 | 0.23 / 0.78 | 0.66 / 0.86 | 0.54 / 0.13 |
| tube | 0.735 | 1606 / 1334 | 0.98 / 0.84 | 0.73 / 0.60 | 0.42 / 0.74 | 0.71 / 0.83 | 0.10 / 0.04 |
| tube | 0.367 | 6536 / 5428 | 0.59 / 0.47 | 0.45 / 0.30 | 0.17 / 0.70 | 0.73 / 0.88 | 0.52 / 0.14 |
| notch | 0.748 | 2716 / 1880 | 0.97 / 0.88 | 0.60 / 0.77 | 0.36 / 0.71 | 0.65 / 0.88 | 0.16 / 0.05 |
| notch | 0.374 | 6942 / 6382 | 1.00 / 0.85 | 0.63 / 0.58 | 0.12 / 0.77 | 0.69 / 0.90 | 0.42 / 0.13 |
| tilted-offset-tube | 0.861 | 1248 / 1066 | 0.80 / 0.77 | 0.69 / 0.71 | 0.09 / 0.80 | 0.56 / 0.85 | 0.08 / 0.03 |
| tilted-offset-tube | 0.43 | 4260 / 3916 | 0.58 / 0.54 | 0.42 / 0.36 | 0.44 / 0.71 | 0.76 / 0.80 | 0.27 / 0.11 |
| sharp-v-notch | 0.568 | 1228 / 1386 | 0.00 / 0.00 | 0.00 / 0.00 | 0.38 / 0.69 | 0.66 / 0.86 | 0.06 / 0.05 |
| sharp-v-notch | 0.284 | 4920 / 4992 | 0.00 / 0.00 | 0.00 / 0.00 | 0.37 / 0.83 | 0.69 / 0.90 | 0.23 / 0.12 |
| short-bevel | 0.502 | 1302 / 1174 | 0.00 / 0.00 | 0.00 / 0.00 | 0.06 / 0.14 | 0.65 / 0.82 | 0.07 / 0.06 |
| short-bevel | 0.251 | 5084 / 4808 | 0.00 / 0.00 | 0.00 / 0.00 | 0.14 / 0.26 | 0.68 / 0.87 | 0.26 / 0.09 |
| cross-bores | 0.693 | 4450 / 3136 | 0.99 / 1.20 | 0.88 / 0.83 | 0.21 / 0.73 | 0.69 / 0.86 | 0.35 / 0.09 |
| cross-bores | 0.346 | 11298 / 10286 | 0.95 / 0.78 | 0.75 / 0.77 | 0.27 / 0.74 | 0.70 / 0.89 | 0.96 / 0.25 |
| ported-shell | 0.75 | 1922 / 2902 | 0.88 / 0.61 | 0.63 / 0.38 | 0.39 / 0.37 | 0.44 / 0.46 | 0.17 / 0.10 |
| ported-shell | 0.375 | 6702 / 7348 | 0.76 / 0.49 | 0.51 / 0.32 | 0.24 / 0.42 | 0.81 / 0.80 | 0.61 / 0.23 |
| filleted-bracket | 1.95 | 3146 / 2836 | 1.01 / 0.59 | 0.60 / 0.59 | 0.43 / 0.66 | 0.66 / 0.81 | 0.21 / 0.08 |
| filleted-bracket | 0.976 | 7870 / 6458 | 1.07 / 0.97 | 0.68 / 0.87 | 0.36 / 0.72 | 0.69 / 0.88 | 0.49 / 0.13 |
| elliptic-loft | 1.94 | 1404 / 1184 | 0.97 / 1.00 | 0.97 / 0.79 | 0.52 / 0.63 | 0.70 / 0.81 | 0.14 / 0.17 |
| elliptic-loft | 0.968 | 3578 / 2970 | 0.83 / 0.96 | 0.77 / 0.86 | 0.53 / 0.62 | 0.78 / 0.89 | 0.34 / 0.25 |
| sealed-housing | 1.9 | 2482 / 2618 | 0.00 / 0.00 | 0.00 / 0.00 | 0.46 / 0.73 | 0.70 / 0.86 | 0.12 / 0.06 |
| sealed-housing | 0.952 | 9682 / 9658 | 0.00 / 0.00 | 0.00 / 0.00 | 0.41 / 0.82 | 0.73 / 0.90 | 0.46 / 0.16 |
| tilted-torus | 0.603 | 2934 / 2856 | 0.84 / 0.70 | 0.00 / 0.00 | 0.66 / 0.67 | 0.75 / 0.85 | 0.18 / 0.07 |
| tilted-torus | 0.301 | 5730 / 2856 | 0.80 / 1.41 | 0.00 / 0.00 | 0.70 / 0.67 | 0.77 / 0.85 | 0.36 / 0.06 |
| oblique-stepped-sleeve | 0.697 | 1880 / 1384 | 0.93 / 1.06 | 0.66 / 0.78 | 0.25 / 0.60 | 0.66 / 0.65 | 0.13 / 0.04 |
| oblique-stepped-sleeve | 0.349 | 5632 / 4974 | 0.68 / 0.51 | 0.42 / 0.41 | 0.27 / 0.73 | 0.64 / 0.86 | 0.40 / 0.13 |

- Both routes returned closed surfaces with every CAD face matched in all 28 settings, and each repeat gave the same mesh.
- Meshers stayed within 1.07 tolerances everywhere and within the tolerance in 25 settings. Its remesher measures error against a tessellation whose chord is a fifth of the tolerance, so it promises 1.2 tolerances against the exact solid. Gmsh reached 1.41 tolerances and met the tolerance in 23 settings. On the torus its curvature criterion sets the edges at both sizes, so it returned the same 2856 triangles for half the tolerance.
- Edges between faces stay on the CAD curves within 0.97 tolerances for Meshers and 0.87 for Gmsh. Solids made only of planes (box, V notch, bevel, housing) are exact for both.
- Meshers used a median 1.10 times as many triangles as Gmsh (0.66 to 2.01) and a median 2.8 times as long (0.79 to 6.2), and its time includes the STEP import.
- The largest gap is the worst triangles. Mean quality is similar, but the 1st percentile radius ratio has a median of 0.69 for Meshers against 0.86 for Gmsh, and the worst triangle ranges from 0.06 to 0.70 against 0.14 to 0.84.

## Replay

From the repository root, use a Python environment with this branch's Meshers wheel, Gmsh 4.15.2, NumPy and SciPy. The queue host must make `pueue_progress` importable.

```sh
qrun -l "CAD surfaces against Gmsh" --progress report --interrupt restart \
  python tools/cad_surface_benchmark.py --repeats 3 --output cad-surface.json
```

Use `--case` with paths under `benchmarks/cad`, `--route` and `--relative-size` to select runs. Meshing or audit errors are recorded in the results and the run continues.
