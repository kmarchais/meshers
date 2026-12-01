# Shared-edge numbering in straight CAD sweeps

Keep the foldhash implementation from 49fdd0b7. Reusing the repeated Tet4 stencil improved warm generation on all 15 meshes. It reduced the high-water mark during edge numbering, but the complete process used slightly more memory on the largest prism meshes. The prototype is retained as a patch.

On the Ryzen 7 7730U, the largest notch STEP run (497,280 Tet10s) spent 129 ms numbering edges with foldhash and 46 ms with the stencil. The process high-water mark grew by 73 and 51 MiB respectively during that stage. Later work set a higher peak. With the validation libraries loaded, first-call RSS was 514 and 518 MiB respectively. A second pair of isolated runs without Gmsh or solver imports measured 434 and 438 MiB through the returned mesh. The tube STEP mesh (189,600 Tet10s) spent 40 and 18 ms numbering edges, with stage growth of 36 and 20 MiB. Its complete first-call peak was about 449 MiB in both builds.

## Generation at 0.2 mm

Times are milliseconds. Warm values are medians of three calls after one first call in a fresh Python process. Complete calls include CAD reading, native generation and wrapping the returned arrays. First calls also pay for lazy imports. Native timing comes from the production diagnostics. The baseline ran first in this matrix.

| Fixture | Cells | Warm native, base / prototype | Warm complete, base / prototype | First complete, base / prototype | First-call RSS MiB, base / prototype |
|---|---:|---:|---:|---:|---:|
| notch STEP | 497280 | 235 / 175 | 244 / 184 | 753 / 681 | 514 / 518 |
| notch IGES | 497280 | 236 / 173 | 245 / 181 | 769 / 672 | 513 / 517 |
| tube STEP | 189600 | 104 / 81 | 109 / 86 | 623 / 589 | 449 / 450 |
| tube IGES | 189600 | 99 / 95 | 104 / 100 | 613 / 574 | 449 / 448 |
| plate STEP (holdout) | 477840 | 228 / 172 | 237 / 180 | 758 / 682 | 510 / 512 |

## Scope and checks

The candidate hashes three slabs in first-encounter order. The third slab provides a template for subsequent Tet10s, including IDs inherited from the preceding slab. Surface lookup maps edge endpoints back into that template. The candidate verifies repeated connectivity and uses the generic path for short or irregular layouts. Production cell budgets apply before elevation. Both stage variants rejected a ten-cell budget on both geometries at all three spacings.

The experiment used the production prism and annular APIs at 0.4, 0.25 and 0.2 mm, a million-cell cap and default chord tolerance. Coordinates, Tet10s, Tri6s, tags and periodic pairs matched byte for byte between builds at every size. The solver study's exterior reconstruction checked shared midpoint IDs and the tagged skin. Gmsh integrated the returned cells and reported positive minimum curved determinants in every case. The largest relative volume error was below 4e-7. The 0.4 mm meshes also reproduced the four array digests from the earlier study, including its bidirectional sampled skin check.

At 0.4 mm the earlier Gmsh control generated 27,938 notch STEP tetrahedra in 288 ms plus 161 ms for elevation, and 15,923 tube STEP tetrahedra in 231 ms plus 84 ms for elevation. These are fixed-spacing controls with different cell counts. Finer-spacing Gmsh generation and other hardware configurations were not measured in this local profiling experiment. [Existing controls and geometry measurements](../curved-tet10-profile.md)

## Replay

From the repository root, build the release Python extension at 49fdd0b7. Run the first command for the baseline, apply the prototype patch, rebuild and repeat with a different output filename. Apply the instrumentation patch on top of the prototype and rebuild before the second command. The stage harness runs both numbering paths in separate processes using the same instrumented extension. The first stage pass ran baseline first. The replay runs prototype first and also records complete RSS. Use the same CAD and solver dependencies as the existing study.

```sh
qrun -l 'Profile complete CAD sweep calls' --progress report --interrupt restart --check-start --wait env OPENBLAS_NUM_THREADS=1 python -m benchmarks.cad.sweep_edge_profile complete.json
qrun -l 'Measure sweep edge stage' --progress report --interrupt restart --check-start --wait env OPENBLAS_NUM_THREADS=1 python -m benchmarks.cad.sweep_edge_stages stages.json
```

[Raw measurements and machine snapshot](measurements.json)
