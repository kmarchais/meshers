# Local refinement for bore-pressure compliance

The 5 mm stepped sleeve carries 1 MPa on its bore with the bottom annulus clamped. The material, Tet10 formulation, axisymmetric P2 reference, pressure integration, solver and acceptance tests are those of the [uniform pressure study](sleeve-pressure.md). The reference compliance is 98.29575 N·mm with a 0.03381 N·mm empirical allowance. The 1% test includes that allowance.

## Choosing the refinement region

Starting from the level-3 axisymmetric solution (98.23159 N·mm), refine once on triangles whose centroid lies within 0.5 mm of the clamp, bore or reentrant shoulder at (3.5, 2) mm. Conforming refinement also splits some neighboring triangles. The compliance increases were 0.04521, 0.03799 and 0.00172 N·mm respectively. These are separate sensitivity tests on nested spaces. Their gains overlap and depend on the starting triangulation.

The intersection of the two bands accounts for most of the response. Refining only the 0.5 × 0.5 mm neighborhood of the clamp/bore junction recovered 0.03792 N·mm at level 3 and 0.01359 N·mm at level 4. Refining the remaining clamp recovered 0.00738 and 0.00253 N·mm. Refining the remaining bore recovered 0.00086 and 0.00002 N·mm. These partitions assign triangles by centroid before conformity closure. [Axisymmetric region trials](2026-12-01-sleeve-clamp.json)

## Mesh sizing and timing

The specimen-frame size increases linearly from the clamp value at z = 0 to the background value at z = 1 mm. Native revolution first samples the original CAD meridian at background spacing. Each resulting straight segment splits into equal pieces according to its midpoint size, and each piece inherits its parent's face tag. The interior triangulation and angular sectors use the background setting. Gmsh 4.15.2 evaluates the same physical size law in 3D with a size callback, quadratic Delaunay meshing and seed 1. Both routes import the actual exchange file.

On upright STEP, both routes tried the same three background/clamp pairs in mm, (1.0, 0.45), (1.25, 0.50) and (1.50, 0.45). Each also repeated its fastest accepted uniform setting from the pinned grid. The fastest median local setting passing every gate in all three trials was frozen before either rotated fixture ran. Native selected (1.25, 0.50) and Gmsh selected (1.50, 0.45). Each validation trial ran in a fresh process. Times sum CAD generation, assembly and sparse direct solve. They exclude the separate exterior readback and bidirectional distance sampling. The rotated inputs change orientation and exchange representation while retaining the same physical specimen.

## Fixed-error results

Each time is the median of three generation + assembly + solve totals on the Ryzen 7 7730U. The uniform column uses the accepted settings from the previous grid.

| Fixture | Route | Uniform / local time (s) | Uniform / local free DOFs | Uniform / local error incl. allowance |
| --- | --- | ---: | ---: | ---: |
| STEP | revolution | 1.900 / 1.140 | 9,516 / 7,920 | 0.654% / 0.753% |
| STEP | gmsh | 2.074 / 0.624 | 14,520 / 8,325 | 0.600% / 0.677% |
| IGES | revolution | 1.708 / 1.167 | 10,764 / 7,920 | 0.615% / 0.753% |
| IGES | gmsh | 1.744 / 0.726 | 14,427 / 8,379 | 0.587% / 0.672% |
| IGES | gmsh-sewn | 1.752 / 0.734 | 14,427 / 8,379 | 0.587% / 0.672% |
| Rotated STEP | revolution | 1.912 / 1.317 | 9,984 / 7,776 | 0.627% / 0.632% |
| Rotated STEP | gmsh | 1.637 / 0.727 | 14,256 / 8,394 | 0.607% / 0.678% |
| Rotated IGES | revolution | 1.690 / 1.611 | 9,516 / 8,352 | 0.947% / 0.671% |
| Rotated IGES | gmsh | failed / failed | failed / failed | failed / failed |
| Rotated IGES | gmsh-sewn | 1.951 / 0.626 | 14,397 / 8,226 | 0.587% / 0.672% |

On rotated STEP, local sizing reduced median total time by 31% for native revolution and 56% for Gmsh. On rotated IGES, native gained 4.7% and sewn Gmsh gained 68%. The tuned Gmsh route was fastest on both rotated fixtures. On rotated STEP it carried 8% more free DOFs than native, but its median direct solve took 0.516 s against 1.193 s. Three repetitions characterize these runs on one CPU.

All accepted local solves read seven distinct exterior patches, with pressure on tag 7 and all bottom Tri6 nodes clamped on tag 1. Integrated pressure area ranged from 62.82935 to 62.83163 mm² against 20π mm². The maximum sampled forward and reverse distances were 0.001725 and 0.001503 mm, the largest volume discrepancy was 0.00157%, and the smallest sampled Jacobian ratio was 0.354. The whole-cell curved Jacobian check passed. Every relative residual was below 6 × 10⁻¹⁴. The snapshots include Tet10 and node counts, memory, timings per stage and readback per run.

Raw rotated IGES failed every Gmsh attempt. At 0.65 mm Gmsh returned no Tet10 volume. At local spacing it reported shared nodes on curve 12. Sewing at 1e-5 mm preserved the seven tags and both quadratic traces on each seam. The median sewing and synchronization time for local meshes was 4.4 ms on upright IGES and 14.8 ms on rotated IGES, included in generation medians of 92.7 and 113.9 ms. The latter also include import, mesh generation, tag checks and seam readback. [Training, validation and failures](2026-12-01-sleeve-local.json)

Uniform meshes at the frozen background spacing missed the compliance target in all 27 completed solves. On rotated STEP and IGES their errors were 1.270% and 1.383% for native revolution, and 1.830% and 1.960% for Gmsh (sewn for IGES). The other three raw rotated IGES runs failed during generation. This control isolates the effect of adding local samples at fixed background spacing. Across both grids, 66 trials passed, 27 missed a target and nine failed. [Matched background controls](2026-12-01-sleeve-background.json)

The study covers one geometry, one load and one CPU. OMEN, Lenovo, G3 and MacBook runs remain pending because the benchmark host has no configured outbound access. Local sizing remains a benchmark prototype.

## Replay

Run each command from the repository root in the solver environment with the pinned release binding, Gmsh, OCP, scikit-fem and the shared queue tools. The third command reads the completed first snapshot. The driver selects candidates by measured time, so another CPU can select a different pair.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
corpus=benchmarks/cad/corpus
qrun -l "Local sleeve meridian refinement" --progress report --interrupt restart --check-start -- \
  python demos/solver/cad_sleeve_local.py "$corpus/2026-12-01-sleeve-local.json"
qrun -l "Resolve clamp and bore junction" --progress report --interrupt restart --check-start -- \
  python demos/solver/cad_sleeve_clamp.py "$corpus/2026-12-01-sleeve-clamp.json"
qrun -l "Uniform controls at frozen background sizes" --progress report --interrupt restart --check-start -- \
  python demos/solver/cad_sleeve_local.py "$corpus/2026-12-01-sleeve-background.json" \
  "$corpus/2026-12-01-sleeve-local.json"
```

## Sparse factorization at the frozen sizes

On upright STEP the reduced native stiffness matrix has 538,272 stored entries, against 528,219 for Gmsh. SuperLU with COLAMD produces 10.24 million stored entries across L and U for native and 6.51 million for Gmsh, fill ratios of 19.0 and 12.3. Median factorization takes 1.015 and 0.402 s, respectively, versus 0.007 and 0.005 s for one triangular solve. The native penalty comes from eliminating this mesh graph in the chosen order. Changing only the equation order reverses the timing on both rotated sleeves. These trials do not distinguish how much of the original fill difference comes from connectivity versus input numbering.

Each case regenerates its mesh from the pinned CAD file and frozen settings. The earlier archive contains measurements rather than mesh arrays. The replay checks cell, node and DOF counts, seven-patch readback, bore face count, clamp and pressure labels, acceptance and compliance against that archive. Each ordering receives the same assembled matrix and load. The snapshot records their joint digest. Only the free equations move, after applying pressure and constraints. Every recovered displacement agrees with the original direct solve within absolute and relative tolerances of 1e-10. The largest relative sleeve residual was 4.84e-14.

Three repetitions cycle the ordering sequence within each case on one Ryzen 7 7730U with the original single-thread settings. Times below include CSR-to-CSC conversion, any explicit permutation, SuperLU factorization and one solve with inverse permutation. Factor times include SuperLU's internal ordering. RCM uses SciPy's symmetric reverse Cuthill–McKee permutation followed by SuperLU NATURAL. Upright STEP selected the smallest median total separately for each route. MMD_AT_PLUS_A gave the smallest factors on both upright meshes but took 0.312 s for native and 0.675 s for Gmsh. Fill alone does not predict elapsed time.

| Fixture | Native COLAMD / RCM (s) | Gmsh COLAMD / RCM (s) |
| --- | ---: | ---: |
| Upright STEP | 1.025 / 0.250 | 0.410 / 0.396 |
| Rotated STEP | 1.208 / 0.228 | 0.519 / 0.408 |
| Rotated IGES | 1.331 / 0.278 | 0.382 / 0.378 (sewn) |
| Independent straight tube STEP | 0.618 / 0.171 | 0.413 / 0.212 |

Raw rotated IGES failed at generation in the original study. The independent 1 mm tube uses the annular route, sliding caps and the Lamé reference. Both direct solutions pass the existing pressure-work and residual checks, with bore-volume errors of 0.0434% for native and 0.0571% for Gmsh. RCM remains a benchmark option. Other CPU configurations remain pending. [Individual timings and factor counts](2026-12-01-sleeve-ordering.json)

In the same solver environment, run the sleeve command first to freeze the ordering, then the tube command.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
qrun -l "Sleeve ordering" --progress report --interrupt restart --check-start -- python demos/solver/cad_sleeve_ordering.py
qrun -l "Tube ordering" --progress report --interrupt restart --check-start -- python demos/solver/cad_sleeve_ordering.py --tube
```
