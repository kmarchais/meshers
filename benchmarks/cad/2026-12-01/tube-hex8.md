# Annular Hex8 pressure test

At 0.6 mm spacing the STEP and IGES tubes expanded by 0.517531 mm³ under pressure. The plane-strain Lamé reference is 0.521308 mm³. This was the coarsest tested Hex8 setting to meet the 1% bore-expansion target. The outer wall chord sag was 0.00878 mm and the signed-volume error was 0.234%. For these straight regular polygonal walls the sag bounds the distance in both directions, including at the cap rims.

The following IGES trials used the same 3 and 5 mm radii, 4 mm height and 1 MPa bore pressure. The material has Young's modulus 1000 MPa and Poisson's ratio 0.25. Both caps constrain axial displacement and three in-plane DOFs fix rigid motion. Times and peak process memory are medians of three fresh single-threaded workers on the Ryzen 7 7730U. Generation starts after backend import. Assembly includes force construction and constraint reduction. Each element formulation uses its own assembly implementation.

| Route | Size (mm) | Cells | Free DOFs | Bore error | Generation (s) | Assembly (s) | CG (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers annular Hex8 | 0.60 | 1,484 | 5,827 | 0.725% | 0.017 | 0.762 | 0.079 | 484 |
| Gmsh transfinite Hex8 | 0.60 | 1,568 | 6,157 | 0.690% | 0.035 | 0.823 | 0.053 | 486 |
| Meshers annular Tet4 | 0.40 | 23,700 | 14,691 | 0.983% | 0.010 | 0.147 | 0.216 | 464 |
| Gmsh HXT Tet4 | 0.32 | 26,820 | 17,265 | 0.968% | 0.190 | 0.208 | 0.292 | 223 |
| Meshers annular Tet10 | 2.00 | 288 | 1,869 | 0.411% | 0.008 | 0.021 | 0.035 | 358 |
| Gmsh Delaunay Tet10 | 2.00 | 231 | 1,402 | 0.495% | 0.015 | 0.016 | 0.024 | 100 |

The Hex8 trial spent another 0.021 s writing and reading the volume and surface VTKHDF files. The solver matched each quad to a unique exterior facet and identified one distinct tag on each cap and wall. The Q1 volume and face integrals used two Gauss points per direction. The load assembled from the solver's bore normals agreed with the separately assembled oriented quad traction to 10⁻¹² N absolute tolerance. The volume change integrates the solved displacement over these same planar bore quads. Jacobi-preconditioned CG used zero relative tolerance and 10⁻¹⁰ N absolute tolerance. Acceptance required equilibrium within 10⁻⁸ N, wall sag within 0.1 mm, volume within 1% and bore expansion within 1%.

Of the 30 Hex8 trials, 12 met all targets. At spacings of 2.0, 1.0 and 0.75 mm, bore-expansion errors were 6.60%, 2.39% and 1.22%. The rotated STEP geometry holdout used different radii (2.1 and 3.8 mm), a 2.7 mm length and a 0.717 rad seam offset. Its imported face IDs and seam vertices survived meshing. The holdout covered geometry only. The reader rejected 0.000001 and 0.18 mm eccentricities. Measurements on other machines are pending because the benchmark host has no configured outbound access to them.

To replay a worker with the CAD and solver dependencies installed, run the following command at the repository root.

```sh
PYTHONPATH=. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python demos/solver/cad_annular_hex8.py benchmarks/cad/fixtures/tube.iges 0.6
```

[Hex8 trials and configuration](tube-hex8.json) · [Tet4 and Tet10 studies](../2026-11-30/tube.md)

## Gmsh transfinite Hex8 reference

Gmsh 4.15.2 imported each exchange file as one solid. Four radial cuts starting at the imported seam split the solid into quarter tubes. Each block retained one quarter of the imported volume, and each wall or cap patch retained one quarter of its original face area. The worker mapped the 16 exterior patches back to the four imported face IDs and checked that every original seam vertex appeared in the mesh. Transfinite curves used equal spacing, with the angular count rounded up on each outer quarter arc. The solver's exterior-facet check covered all exported quads and would expose an unjoined block interface.

At 0.60 mm, Gmsh produced 0.517711 mm³ bore expansion on both formats, with 0.00787 mm outer wall sag and 0.210% signed-volume error. Median IGES generation time included 0.017 s for CAD import, partitioning, face mapping and grid setup. VTKHDF write and read took another 0.022 s. Both Hex8 routes used the same pressure, quadrature, constraints, solver and acceptance limits. Gmsh bore-expansion errors at 1.00 and 0.75 mm were 2.391% and 1.168%. Each format and setting ran in three fresh workers.

A separate STEP worker rotated the imported tube 0.717 rad about its axis before partitioning. The seam moved in world coordinates and the bore-expansion error remained 0.690%. This holdout covers a common rotated seam. The tilted-axis, independently offset seams in the Meshers geometry holdout remain outside this four-quarter reference.

Append `gmsh` to the worker command above to replay the reference, and append `gmsh 0.717` for the rotated case. [Gmsh trials and configuration](tube-gmsh-hex8.json)

## Tilted tube with independent seams

The pressure holdout keeps the 3 and 5 mm radii and 4 mm height of the pressure study. Its base is at (−19, 27, −16) mm, its axis points along (−2, 3, 7), and its bore seam is rotated 0.717 rad from the outer seam. Both files store a solid B-rep. Each route used the same fixture bytes for its 1.0 and 0.6 mm runs. Other machines remain pending.

The solver reads the world-space volume and surface grids, then rotates both the elasticity problem and the cap constraints into the tube frame. Each bore quad contributes a consistent nodal pressure force from its bilinear mapping. The independent force check uses the exact integral of its affine vector area density against each shape function. At 0.6 mm the readback recovered eight connected nodes on each original seam, including both cap endpoints. Every exterior quad retained its imported face ID (outer 1, top 2, bottom 3, inner 4).

Gmsh partitions along each original seam ray and its three quarter turns. The eight sectors cover the input volume and recover each original face area. Inner and outer arcs of the same sector use the count required by its outer arc. The partition timing includes import, rigid placement and face mapping. Meshers used its native annular grid. Neither route needed a separate repair step.

At 0.6 mm the Meshers expansion error was 0.725% and Gmsh's was 0.693% in both formats. At 1.0 mm both missed the 1% target, with errors of 2.388% and 2.204%. The axial controls reproduced the earlier 0.6 mm results. Each timing is one fresh process on the Ryzen 7 7730U. The recorded rows include generation, Gmsh partition setup, readback, assembly, solve, free DOFs, peak memory and the failed coarse trials. [Pressure measurements](tube-offset-hex8.json)

To replay, use the worker command above with `tilted-offset-tube.step` or `tilted-offset-tube.iges` in the same fixture directory and select `meshers` or `gmsh`.
