# Stepped sleeve under bore pressure

The bore carries 1 MPa internal pressure. The entire bottom annulus at z = 0 is clamped. The top, shoulder and external surfaces are traction free. The sleeve uses small-strain isotropic elasticity with E = 2.5 MPa and ν = 0.25. The observable is compliance at the specified pressure, Fᵀu in N·mm. The strain energy under gradual loading is half this value. This linear benchmark uses the same seven-face geometry as the [manufactured sleeve study](sleeve-quadratic.md).

An independent scikit-fem solve uses quadratic displacement triangles on the exact polygonal meridian. The stiffness includes circumferential strain uᵣ/r and the integration weight 2πr. Eight initial triangles undergo two through five uniform refinements. Compliance increases through 98.09651, 98.23159, 98.27885 and 98.29575 N·mm. Successive changes shrink from 0.13507 to 0.04727 to 0.01690 N·mm. The reference allowance of 0.03381 N·mm is twice the last change, an empirical estimate. The 1% acceptance test adds the allowance to the absolute discrepancy and divides by the lower end of the reference interval.

Both 3D routes use displacement Tet10 cells. The solver reads the in-memory Tri6 labels after checking the skin against the Tet10 exterior and matching each patch to its finite profile segment. The pressure integral uses the oriented curved area vector at six quadrature points per bore face. Its radial component must point from the fluid into the solid, and integrated bore area must match 20π mm² within 0.1%. The clamp includes midside nodes. The solver uses a sparse direct factorization and checks the relative residual against 1e-8.

Both sampled boundary distances must be at most 0.002 mm and integrated volume within 0.1% of the exact revolved profile. The independent curved-cell audit checks Jacobians and their whole-cell Bernstein bound. Oblique fixtures use the same size grid, specimen-frame clamp, traction and reference. Gmsh uses quadratic Delaunay tetrahedra, seed 1 and fixed size per run. The separate sewn IGES route uses 1e-5 mm OCC sewing and checks the original tag centers and both traces of each quadratic seam. Generation time includes sewing and seam checks on this route.

Run from the repository root in the solver environment with scikit-fem and the shared queue tools installed.

```sh
qrun -l "Stepped sleeve pressure" --progress report --interrupt restart --check-start -- \
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python demos/solver/cad_sleeve_pressure.py benchmarks/cad/corpus/2026-12-01-sleeve-pressure.json
```

## Fixed-error comparison

Times below sum generation, assembly and solve. Each row gives the fastest accepted size tested on that route. Timings are single observations and exclude the separate surface-distance audit. The [configuration and all attempted runs](2026-12-01-sleeve-pressure.json) include individual timings, memory, failed meshes, geometry diagnostics and solver-read labels. The Ryzen 7 7730U ran these cases. OMEN, Lenovo, G3 and MacBook results are pending because this host has no configured remote access to them.

| Fixture | Route | Size (mm) | Free DOFs | Compliance error incl. allowance | Time (ms) |
| --- | --- | ---: | ---: | ---: | ---: |
| IGES | gmsh | 0.65 | 14,427 | 0.587% | 1731 |
| IGES | gmsh-sewn | 0.65 | 14,427 | 0.587% | 1726 |
| IGES | revolution | 1.0 | 10,764 | 0.615% | 1668 |
| STEP | gmsh | 0.65 | 14,520 | 0.600% | 2031 |
| STEP | revolution | 1.0 | 9,516 | 0.654% | 1954 |
| Rotated IGES | gmsh | No accepted size | — | — | — |
| Rotated IGES | gmsh-sewn | 0.65 | 14,397 | 0.587% | 1957 |
| Rotated IGES | revolution | 1.0 | 9,516 | 0.947% | 1640 |
| Rotated STEP | gmsh | 0.65 | 14,256 | 0.607% | 1585 |
| Rotated STEP | revolution | 1.0 | 9,984 | 0.627% | 1914 |

Across the grid, 13 settings passed, 18 missed a target and nine failed. On both rotations, native revolution reached the tolerance at 1 mm and Gmsh needed 0.65 mm. On rotated STEP, Gmsh finished 0.33 s sooner despite carrying 43% more free DOFs. On rotated IGES, all four raw Gmsh imports failed. Sewing recovered one accepted size. The native rotated IGES result passed closest to the limit at 0.947%. These rankings cover the tested sizes and one timing per setting.
