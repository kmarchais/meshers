# Curved Tet10 generation at 0.4 mm

On the Ryzen 7 7730U, changing the randomized hasher used to number shared edges reduced native mesh generation time on all six STEP and IGES fixtures. Edge numbers still follow cell traversal order. The change uses the foldhash version already present through Spade.

The baseline was b962ea1ceb50f17175b121368fbe53077e277ff9. A gprofng CPU profile covered 48 calls to generate_cad per fixture in one process. Of the 9.617 sampled CPU seconds, edge_nodes accounted for 2.912 s inclusive (30.3%). Signed-volume integration took 2.141 s inclusive (22.3%). The Jacobian matrix calculation had the highest exclusive time (1.711 s), and contributes to the volume integral. The cylinder-curving routine includes edge numbering. Its 3.202 s inclusive cannot be attributed to projection arithmetic. Reserving hash capacity alone improved the isolated numbering replay but gave mixed full-generation results.

## Generation times

Each native figure is the median of seven warm calls in milliseconds after discarding one warmup, with the changed build measured first in this repeat. Native time includes linear construction, elevation, validation, volume diagnostics and result-array construction. Both routes exclude CAD import. Gmsh generated a linear volume mesh and called setOrder(2) with curved boundaries enabled. Each Gmsh phase was timed once per fixture per run. Both routes used the same file and 0.4 mm spacing. Their element counts differ.

| Fixture | Native cells | Baseline ms | Changed ms | Gmsh cells | Gmsh linear ms | Gmsh elevation ms |
|---|---:|---:|---:|---:|---:|---:|
| notch.step | 61,980 | 28.29 | 21.42 | 27,938 | 288.1 | 160.8 |
| notch.iges | 61,980 | 27.70 | 22.58 | 27,935 | 286.7 | 151.8 |
| plate.step | 60,600 | 27.66 | 20.57 | 26,705 | 297.3 | 153.6 |
| plate.iges | 60,600 | 27.62 | 22.09 | 26,760 | 322.2 | 148.2 |
| tube.step | 23,700 | 14.06 | 11.22 | 15,923 | 231.3 | 83.9 |
| tube.iges | 23,700 | 13.84 | 11.02 | 15,815 | 246.1 | 87.9 |

## Output checks

For each fixture the pinned and changed builds returned byte-identical coordinates, Tet10 and Tri6 connectivity, and face tags. An exterior reconstruction checked shared midpoint IDs and the tagged skin. Gmsh read the returned coordinates and connectivity after the VTK-to-Gmsh edge permutation. Its minimum Jacobian determinant was positive for every mesh. Its degree-three volume integral gave a maximum relative error of 7.77e-7 against the analytic solid. The independent Gmsh-generated meshes had positive minimum determinants and relative volume errors below 4.25e-7.

Sampling every curved boundary triangle in both meshes with four subdivisions per edge gave a maximum native-to-Gmsh distance of 0.001037 mm and a maximum reverse distance of 0.000812 mm. These distances include the planar tessellation error of the comparison skin. The study measures generation and geometry on one CPU. It includes no solver timing or fixed-error FEA comparison.

## Replay

Build the Python extension in release mode at each revision. With the CAD, solver-study and queue progress dependencies available, run the following command at the repository root in each environment.

```sh
qrun -l 'Profile curved CAD generation' --check-start --wait --interrupt restart --progress report env OPENBLAS_NUM_THREADS=1 python -m benchmarks.cad.profile_tet10 result.json
```

The [measurements](curved-tet10-profile.json) include both build orders, the reserve-only trial, a separate boundary comparison, individual native timings, array digests, and the hardware snapshot.
