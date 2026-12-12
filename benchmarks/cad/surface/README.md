# Native CAD surface comparison

On 12 December 2026 Meshers returned a surface in 20 of 28 settings and passed all three audit checks in 19. Gmsh returned 28 surfaces and passed in 23. The [measurements](2026-12-12-windows.csv) retain failures and all three timings for completed settings. One setting means one STEP file and one target spacing.

| Outcome | Meshers | Gmsh |
| --- | ---: | ---: |
| Closed with matched face tags | 20 | 28 |
| Also within sampled distance tolerance | 19 | 23 |
| Above sampled tolerance | 1 | 5 |
| No supported native construction | 8 | 0 |

For the 17 settings that passed on both routes, the median Meshers to Gmsh ratio was 2.30 for time and 1.08 for triangle count. The median first-percentile radius ratio was 0.735 for Meshers and 0.860 for Gmsh. Each comparison uses the same spacing request. These are surface measurements, with no solver or peak memory comparison.

The coarse stepped sleeve exceeded the sampled tolerance for both routes. Meshers reached 0.03748 mm against 0.03485 mm. Its internal tolerance applies to the native seed, so the exact CAD audit is a separate check. Cross bores, the ported shell, the filleted bracket and the elliptic loft failed at both sizes in Meshers. The native methods cannot construct these solids yet.

## Configuration

Windows 11 x86-64 build 26300, Core i7-12700H, 20 logical processors, 31.7 GiB RAM. Python 3.12.10, NumPy 2.5.0, SciPy 1.18.1, Meshers 0.3.1 release build with OCCT 8.0.2 and Gmsh 4.15.2. Other configurations remain unmeasured.

The first sweep used `c21b97f5`. It exposed empty coordinate pairs in the optimized Windows bridge on both solids of revolution. The `7f8a221b` replay used the corrected bridge on the same wheel and replaced the torus, stepped sleeve and box rows. Both box meshes matched their original hashes at both sizes. All successful repeats had identical hashes within each setting.

Each route reads the same file at 5% and 2.5% of its bounding-box diagonal and uses a tolerance of 5% of the target length. Meshers uses a minimum length of one twentieth of the target, gradation 0.3 and ten passes. Gmsh uses Frontal-Delaunay, one thread, seed 1 and 16 segments per circle. The timer wraps import through extraction of the tagged arrays. Three repeats alternate the starting route. There is no discarded warmup. Ratios use the per-setting median time and exclude the independent audit.

## Audit

The audit measures both meshes the same way against the exact B-rep using the Open CASCADE kernel inside Gmsh.

- **Mesh to CAD.** The vertices, centroids and edge midpoints of every triangle are projected onto the CAD face their tag maps to.
- **CAD to mesh.** The nodes of a Gmsh mesh eight times finer lie on the exact faces. Each node is measured against the nearest of the 32 triangles whose centroids are closest, which is an upper bound on its distance to the mesh.
- **Sharp edges.** The midpoint of every edge between two tags is measured against the CAD curves the two faces share.
- **Volume, topology and quality.** The signed volume is compared with the exact one. The surface must be closed with every edge wound once each way. The radius ratio is twice the inradius over the circumradius, so 1 means equilateral.

Tags are matched to CAD faces one to one by an assignment. The cost of a pair adds two 95th percentile distances from the tag's centroids to the face, and from the tag's border vertices to the face's curves. Every distance is sampled at the points listed above.

## Replay

Install this branch's release wheel and the packages above. The queue host needs `pueue_progress`. The output JSON includes input hashes, configuration, per-run times and errors.

```sh
qrun -l "CAD surfaces against Gmsh" --progress report --interrupt restart --check-start python tools/cad_surface_benchmark.py --repeats 3 --output cad-surface.json
```

Select a subset with `--case`, `--route` or `--relative-size`.
