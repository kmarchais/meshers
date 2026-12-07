# CAD coverage and Tet4 accuracy

All 14 STEP and IGES files in the coverage study passed the geometry checks. Native Meshers meshed four shapes. The stepped block with a blind bore, filleted bracket and elliptic loft used the explicit Gmsh HXT backend.

Native Meshers reached the same FEA tolerances with about 76% fewer Tet4s on the rotated stair and 12% fewer on the twin-bore plate. At comparable counts, the housing had nearly identical energy error on both routes. On this build, the thin skew plate favored HXT for both time and count at the tested energy tolerance. A [follow-up on oblique sweeps](oblique-holdout/diagonals.md) reached the same limit with 1,247 native tetrahedra. [Worker records and settings](2026-12-04-generalization.json)

## CAD coverage

| Fixture | Feature | Passing method, both formats | Worst sampled distance, mm |
| --- | --- | --- | --- |
| Twin-bore plate | Two circular bores and a 0.6066 mm ligament | lattice-prism | 0.044487 |
| Skew plate | Tilted, skew planar sweep | lattice-prism | 1.5527e-08 |
| Stepped block | Reentrant step and a 6 mm deep blind bore | gmsh | 0.0089004 |
| Filleted bracket | Two radii and a blind pocket | gmsh | 0.0098049 |
| Elliptic loft | Offset elliptic sections with a B-spline wall | gmsh | 0.027637 |
| Sealed housing | One material component with two boundary shells | orthogonal | 0 |
| Rotated stair | Three tiers with trimmed terraces | orthogonal | 3.1183e-09 |

The three curved shapes used `curvature_segments=48`. Several uniform HXT settings missed their sampled boundary tolerance. The benchmark covers watertight single solids, including the housing's enclosed cavity. The native orthogonal route requires straight axis-aligned trims in a local rigid frame and supports up to 32 faces and 100,000 boxes between CAD planes.

Existing annular and revolution routes passed the tube, tilted torus and oblique stepped sleeve geometry controls. Raw HXT could not mesh the sleeve IGES volume at the tested setting. In the separate tutorial component, incomplete IGES trims prevented construction of a watertight reference. Both HXT paths meshed its saved recovered solid. [Fixture construction and hashes](README.md) · [Earlier trim recovery study](../partition/README.md)

## FEA at comparable Tet4 counts

STEP medians use three fresh workers per setting. The matched STEP meshes differ by less than 5% in Tet4 count. Audited times include mesh generation, geometry, VTKHDF skin readback, assembly and solve. Entries show native Meshers / Gmsh HXT.

| Matched STEP setting | Tet4s | Generate ms | Audited s | FEA error | Tet4 MMG p05 | CAD-edge Tri3 MMG p05 |
| --- | --- | --- | --- | --- | --- | --- |
| Sealed housing / orthogonal | 6,624 / 6,500 | 27.1 / 68.4 | 0.689 / 0.925 | 9.70% / 9.57% | 0.609 / 0.447 | 0.844 / 0.933 |
| Rotated stair / orthogonal | 1,584 / 1,637 | 32.5 / 43.2 | 0.333 / 0.436 | 8.69% / 15.39% | 0.537 / 0.463 | 0.799 / 0.902 |
| Skew plate / lattice-prism | 7,383 / 7,705 | 27.6 / 100.2 | 0.638 / 1.319 | 13.01% / 4.24% | 0.242 / 0.468 | 0.510 / 0.924 |
| Skew plate / polyhedral | 6,675 / 6,730 | 179.1 / 92.8 | 1.270 / 1.218 | 5.40% / 4.64% | 0.233 / 0.453 | 0.367 / 0.923 |
| Twin-bore plate / lattice-prism | 17,606 / 16,769 | 49.7 / 157.3 | 2.048 / 2.735 | 6.70% / 6.59% | 0.678 / 0.450 | 0.862 / 0.911 |

FEA error is the relative energy norm for the cubic verification load and relative RMS stress in the ligament for the twin-bore plate. The CAD-edge sample includes triangles touching a vertex of a mesh edge shared by two face tags. HXT had a higher fifth-percentile triangle score in every pair. On the skew plate the surface gap was especially large. The convex cutter improved the energy error but further lowered the edge triangle score.

## Cells needed for a shared FEA target

Each row uses the smallest tested native and Gmsh settings that passed on both formats. The housing, stair and skew plate use a 10% relative energy-norm limit for cubic elasticity. The twin-bore plate uses 2% strain-energy error and 12% ligament stress RMS. Each setting also meets its geometry and solver checks.

| Fixture | STEP Tet4s | STEP audited s | IGES Tet4s | IGES audited s |
| --- | --- | --- | --- | --- |
| Sealed housing | 6,624 / 6,500 | 0.689 / 0.925 | 6,624 / 6,500 | 0.665 / 0.948 |
| Rotated stair | 1,584 / 6,768 | 0.333 / 1.014 | 1,584 / 6,881 | 0.328 / 0.973 |
| Skew plate | 4,907 / 2,982 | 0.990 / 0.688 | 4,907 / 2,986 | 1.028 / 0.701 |
| Twin-bore plate | 8,952 / 10,208 | 1.682 / 2.120 | 8,952 / 10,208 | 1.643 / 2.189 |

Each pair reads native / HXT. The passing skew comparison uses the native convex cutter. The passing HXT mesh had only one free displacement node because the manufactured solution prescribes every CAD face. Coarser HXT meshes had zero free nodes and are retained as solver failures. On this load, the native sweep at 1 mm passed with 26,928 STEP tetrahedra and 7.95% error.

| Passing STEP setting | Free DOFs | Generate ms | Assemble ms | Solve ms | Peak worker MiB |
| --- | --- | --- | --- | --- | --- |
| Sealed housing | 1,890 / 1,071 | 27.1 / 68.4 | 54.0 / 54.0 | 5.4 / 4.1 | 489.5 / 506.4 |
| Rotated stair | 378 / 1,539 | 32.5 / 83.9 | 15.5 / 58.1 | 2.6 / 6.2 | 452.7 / 508.8 |
| Skew plate | 759 / 3 | 140.4 / 57.1 | 38.8 / 30.0 | 2.6 / 1.3 | 483.9 / 481.6 |
| Twin-bore plate | 5,809 / 7,327 | 32.1 / 116.4 | 61.7 / 75.9 | 28.8 / 41.2 | 565.6 / 588.5 |

The archive also records nodes, assembly and solve times, and peak worker memory for IGES. Audited times include the face geometry checks and export readback, so they exceed the sums of the three stages above.

## Thin ligament under tension

The 38 × 24 × 8 mm plate has two through-bores with radii 5.2 and 4.8 mm. The end at y = 0 fixes in-plane motion. The end at y = 24 mm moves 0.024 mm along y and stays fixed along x. The bottom cap fixes axial motion. The bore walls and remaining faces carry zero traction. Young's modulus is 1,000 MPa and Poisson's ratio is zero. The extrusion admits a plane-strain reduction under this load.

The independent reference meshed exact circular holes in two dimensions with curved Tri6 geometry and assembled small-strain vector elasticity in scikit-fem. Its three refinements used 23,394, 51,966 and 113,968 free DOFs. The finest energy was 2.1660877 N·mm and the mean ligament tensile stress was 3.9228 MPa. The last refinement changed the reference tensor by 0.040% in the ligament and 0.112% in the remaining whole-solid sample.

The error uses raw unsmoothed stresses at 2,048 common ligament probes and 1,682 inset whole-solid probes. The ligament probes span 0.40 mm along the centerline and 1.20 mm transverse to it, at common heights through the plate. The benchmark locates every probe in its actual tetrahedron and checks the free-equation residual. The centerline gap uses solver-read bore tags at nine heights.

| Ligament STEP setting | Tet4s | Energy error | RMS stress error | CAD-edge Tri3 p05 | Max sampled gap, mm |
| --- | --- | --- | --- | --- | --- |
| Lattice with rim growth, fewest | 8,952 | 1.924% | 7.47% | 0.862 | 0.64029 |
| Gmsh curvature, fewest | 10,208 | 1.910% | 7.06% | 0.892 | 0.62654 |
| Lattice with rim growth, matched | 17,606 | 1.567% | 6.70% | 0.862 | 0.64248 |
| Gmsh curvature, matched | 16,769 | 1.433% | 6.59% | 0.911 | 0.62002 |

The exact circular gap is 0.60660 mm. A [follow-up on circular rim sampling](bore-clearance.md) reproduced that gap at all nine measured heights. HXT held the gap closer to CAD in both comparisons. At the fixed FEA target, the smallest tested plain lattice needed 10,943 tetrahedra on each exchange. The smallest wall-field Gmsh run needed 12,313–12,315. The curvature control was cheaper and is the HXT result used in the fixed-error table.

In the native rim-growth refinement screen, 48,063 Tet4s gave 0.76% energy error and 6.14% ligament stress error. At 107,590 Tet4s those errors were 0.45% and 4.43%. The arc sag and rim growth varied across this screen. The archive retains the individual settings and misses.

## Faster orthogonal grid assembly

The optimized six-tet split calculates geometry in batches after assembling the global grid. It reproduced coordinates, Tet4s, Tri3s, face tags and node masks exactly on eight housing and stair meshes. Median total generation dropped 12.6–33.4% in nine warm timing pairs per mesh. The largest housing used 220,848 tetrahedra.

The five-tet trial used the same parity across grid faces and preserved the outer boundary and cavity. At 1.5 mm on stair STEP, it reduced the count from 1,584 to 1,320 and increased relative energy error from 8.69% to 13.78%. The six-tet split is the public implementation. [Five-tet experiment](orthogonal-holdout/five-tet-trial.patch)

## Measurement and replay

The cubic load prescribes u = (10⁻⁴(x − c)³, 0, 0) mm on every boundary node, using the same physical center c on both imports. The model uses Lamé parameters λ = μ = 1 MPa and body force (−18 × 10⁻⁴(x − c), 0, 0). The exact displacement solves the elasticity equations on the returned polyhedral solid. The relative energy norm measures discretization error there. The face-distance and volume checks separately measure CAD fidelity.

Mesh-to-CAD distances sample vertices, edge midpoints and centroids against their tagged trimmed faces. CAD-to-mesh distances sample each trimmed parameter domain and trim edges. The audits measure signed volume, shell orientation and count, positive cell volumes, oriented incidence, Euler characteristic, connected material, original face adjacency, and labels after a VTKHDF round trip. The sampled geometry limits are in each worker setting. FEA solves use diagonal-preconditioned CG with relative tolerance 10⁻¹⁰. The raw Gmsh timings use HXT, seed 1 and one thread.

The archive retains all 324 workers. Of these, 229 passed and 95 missed a target, rejected the input, failed to solve, or lacked an eligible reference. The final coverage, screen and repeated comparisons used the implementation committed as `24345e74`. Some runs preceded the commit, so their recorded `git_head` is the parent. The installed module hashes identify the implementation each phase exercised.

All timings cover an AMD Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB OS-visible RAM on x86-64 Linux. The archived runs record hardware and software versions. OMEN access is read-only. Lenovo, Dell G3 and MacBook have no execution route from the measuring host. Results on those configurations remain pending.

Replay the studies from the repository root with the release extension, the IO extra, Gmsh 4.15.2, and the notch study's solver dependencies. Install the test extra on Python 3.11–3.14 for the independent OCP geometry audits. [Dependency setup](../partition/notch-rim-growth.md#replay)

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
archive=benchmarks/cad/generalization/2026-12-04-generalization.json
ref=ligament-reference
qrun -l 'Refine the twin-bore reference' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_bore_ligament.py "$ref"
qrun -l 'Verify CAD coverage' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py "$archive" coverage.json --phase coverage
qrun -l 'Replay FEA finalists' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py "$archive" repeats.json --phase final_repeats --ligament-reference "$ref/plane-0.27.npz"
```

The orthogonal assembly timing compares two historical Python implementations. Run it from commit `7456d3b8` with that checkout's release extension and CAD extra.

```bash
git show 90dd2f06:crates/meshers-python/python/meshers/_cad_orthogonal.py > orthogonal-before.py
qrun -l 'Profile the orthogonal grid' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_orthogonal_profile.py orthogonal-before.py orthogonal-profile.json
```

Use `--phase ligament_repeats` with the same reference file to replay the original wall-field controls and fewer-cell lattice runs. The `five_tet_trial` phase uses the trial patch on `90dd2f06` with the public orthogonal dispatch and curvature sizing from `24345e74`.

The integrated verification passed 586 Python tests and 75 Rust core tests, with 17 Python skips and one Rust ignore. All 11 release fixtures reproduced their archived numerical metrics. A filleted-bracket geometry worker and a twin-bore FEA worker replayed directly from the archive and matched their stored numerical results.
