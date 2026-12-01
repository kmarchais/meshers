# Annular Hex8 pressure test

At 0.6 mm spacing the STEP and IGES tubes expanded by 0.517531 mm³ under pressure. The plane-strain Lamé reference is 0.521308 mm³. This was the coarsest tested Hex8 setting to meet the 1% bore-expansion target. The outer wall chord sag was 0.00878 mm and the signed-volume error was 0.234%. For these straight regular polygonal walls the sag bounds the distance in both directions, including at the cap rims.

The following IGES trials used the same 3 and 5 mm radii, 4 mm height and 1 MPa bore pressure. The material has Young's modulus 1000 MPa and Poisson's ratio 0.25. Both caps constrain axial displacement and three in-plane DOFs fix rigid motion. Times and peak process memory are medians of three fresh single-threaded workers on the Ryzen 7 7730U. Generation starts after backend import. Assembly includes force construction and constraint reduction. Each element formulation uses its own assembly implementation.

| Route | Size (mm) | Cells | Free DOFs | Bore error | Generation (s) | Assembly (s) | CG (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers annular Hex8 | 0.60 | 1,484 | 5,827 | 0.725% | 0.017 | 0.762 | 0.079 | 484 |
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
