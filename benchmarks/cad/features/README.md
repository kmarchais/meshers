# CAD features that challenge tetrahedral meshing

Five single-solid fixtures exercise four distinct failure modes. A reentrant edge concentrates heat flux. A narrow bevel can disappear when a mesher merges nearby features. Intersecting cylinders need a conforming mesh along their common curves. A thin perforated shell can have acceptable total volume even when its two walls get too close locally.

![Five STEP solids, with a close-up of the bevel and cutaways of the bores and shell](geometries.png)

| STEP geometry | Construction in mm | What must survive |
| --- | --- | --- |
| [Reentrant corner](reentrant-corner.step) | 270° sector of an 8 × 8 square, extruded 1 | Two insulated flanks meeting at the singular edge |
| [Sharp V-notch](sharp-v-notch.step) | A 30° notch leaves a 330° material angle in the same square | Notch tip and both flanks |
| [Short bevel](short-bevel.step) | Two 0.025 setbacks on an 8 × 6 × 1 plate | A distinct 0.03536-wide face with its own solver tag |
| [Intersecting bores](cross-bores.step) | Two perpendicular radius-1.5 through-bores in an 8 × 8 × 8 cube | Four arcs of two ellipses, meeting at two four-way junctions |
| [Ported hemisphere](ported-shell.step) | Radii 4.8 and 5, port diameter 0.7 with a 2 mm offset from the axis | Both spherical walls, the rim, the port and local radial thickness |

Each STEP and IGES exchange reopens as one valid, closed B-rep. The generator checks face counts, shell orientation, Euler characteristic and volume. The crossed-bore volume includes the overlap of the two cylinders. The shell reference integrates the eccentric column removed from the hemisphere. [Construction and exchange measurements](manifest.json)

## Heat flow at the two corners

The 1 mm thick plates have unit isotropic conductivity, zero heat sources and insulated flanks and caps. The outer square walls prescribe the temperature at each boundary node. In polar coordinates measured from the positive x flank, the exact temperature is **T = rᵅ cos(αθ)**, with **α = π/ω**, where ω is the material angle in radians. Temperature stays finite at the tip while its gradient diverges. The comparison measures the global relative energy norm of the temperature error. A peak flux at the tip would depend on mesh spacing.

The solver assembles linear Tet4 conduction, eliminates the fixed temperatures and uses a sparse direct solve. It computes the exact energy by radial integration and the discrete cross term by integrating the exact flux against the finite-element temperature on the outer walls. Four independent scikit-fem assemblies on coarse STEP meshes checked the result by integrating the **volume** gradient error at quadrature orders 10 and 18.

The native route uses `generate_cad(method="prism", axial_layers=1)`. The benchmark then scales each vertex's in-plane position by `(max(abs(x), abs(y)) / 4) ** (p - 1)`. This grading is specific to these square sectors. Gmsh uses either HXT or a one-layer extrusion of the imported lower face. The latter checks that all swept faces and the volume match the original CAD. Both Gmsh controls can grade the cap directly with the recorded background size field. The sweep comparison matters because the exact temperature is constant through the thickness.

| STEP route | Tet4s | Energy error | Free DOFs | Generate (s) | Assemble (s) | Solve (s) | Audited (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L, Meshers graded prism | 10,686 | 1.988% | 3,488 | 0.030 | 0.021 | 0.015 | 2.27 | 456 |
| L, Gmsh HXT | 89,410 | 1.726% | 17,498 | 0.385 | 0.129 | 0.852 | 5.91 | 629 |
| L, Gmsh one-layer sweep | 7,992 | 1.629% | 2,636 | 0.074 | 0.014 | 0.011 | 1.83 | 470 |
| V, Meshers graded prism | 44,427 | 1.818% | 14,632 | 0.043 | 0.066 | 0.083 | 9.84 | 499 |
| V, Gmsh HXT | 578,289 | 1.895% | 103,859 | 2.019 | 0.799 | 59.528 | 79.84 | 3,617 |
| V, Gmsh one-layer sweep | 31,983 | 1.610% | 10,584 | 0.262 | 0.059 | 0.071 | 7.44 | 505 |

These are individual measurements at the fewest passing Tet4s tested per route under the 2% limit. Both STEP and IGES passed. HXT gave the best low-end tetrahedral shape scores. On the V-notch its fifth percentile was 0.460, against 0.00069 on the graded native mesh. Thin, elongated cells are effective for this particular load. A load that varies through the thickness needs its own study.

## Remeshing against the physical surfaces

The bevel and bores use the same straight-sided quadratic displacement space on both parent Tet4 meshes. Isotropic elasticity has λ = μ = 1 MPa, with displacement **u = (10⁻⁴(x−c)³, 0, 0)** mm prescribed on every boundary and body force **(−18 × 10⁻⁴(x−c), 0, 0)**. The x origin c is 4 mm for the bevel and 0 for the bores. Quadrature evaluates the strain-energy norm error against the exact solution on each polyhedral volume. CAD distance and volume checks separately bound geometric error. The ported shell has geometry and thickness measurements only. The manufactured bore problem measures discretization error in a smooth displacement field. Peak stresses under pressure or contact would require another load and reference.

Direct CAD, generation from analytic fields and adaptation start from different inputs. The native prism reader rejected the crossed bores, and the native revolution reader rejected the ported shell in both exchange formats. HXT meshed both directly. Native `generate_intersection` takes the defining planes, spheres or cylinders supplied by the fixture. The benchmark restores trimmed CAD face tags from the physical supports. `adapt_intersection` instead starts from a saved, physically tagged STEP Tet4 mesh and uses the same surfaces to project its boundary. All six seeds carry their original point order, connectivity and face tags.

| STEP route | Tet4s | Energy error | Free DOFs | Generate (s) | Assemble (s) | Solve (s) | Audited (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Bevel, Meshers lattice prism | 8,838 | 0.091% | 27,936 | 0.028 | 0.528 | 0.202 | 1.63 | 552 |
| Bevel, Gmsh HXT | 8,543 | 0.097% | 24,165 | 0.093 | 0.590 | 0.174 | 1.88 | 562 |
| Bevel, Meshers, native seed | 9,577 | 0.098% | 31,740 | 0.121 | 0.504 | 0.294 | 1.70 | 572 |
| Bevel, Meshers, HXT seed | 9,455 | 0.098% | 31,227 | 0.112 | 0.501 | 0.281 | 1.66 | 565 |
| Bores, Gmsh HXT | 77,690 | 0.098% | 267,054 | 0.388 | 4.028 | 4.872 | 15.35 | 1,534 |
| Bores, Meshers, native seed | 73,689 | 0.090% | 274,335 | 0.592 | 3.601 | 4.878 | 13.65 | 1,505 |
| Bores, Meshers, HXT seed | 67,886 | 0.097% | 249,288 | 0.881 | 3.452 | 4.547 | 12.78 | 1,425 |

These STEP settings met a **0.1%** relative energy-norm limit. Each row gives the lowest passing count tested for that route and seed, with one observed timing. The full archive includes the larger and failed settings. The remeshing rows exclude creating the saved seed. Creating the native and HXT bevel seeds took 0.013 and 0.026 s. The crossed-bore seeds took 0.191 s from native fields and 0.194 s with HXT. The HXT shell seed took 0.292 s. These seed times exclude audits and disk I/O.

At the looser 0.5% target, direct HXT already passed on the bores with 12,743 cells and 0.422% error. Native remeshing corrected the out-of-tolerance 46,240-cell grid-16 seed to 26,364 cells, 0.01853 mm sampled distance and 0.204% error. On the bevel, refinement of the native seed reduced its error from 0.440% to below 0.1% at the cost of more elements.

Three STEP workers per route reproduced the bevel result. Median generation took 27.2 ms for Meshers and 90.0 ms for HXT. Median audited totals were 1.63 and 1.88 s. At 0.30 mm HXT missed on IGES with 0.101% error. At 0.285 mm it passed on both formats, reaching 0.088% on STEP.

On the crossed bores, refinement of the HXT seed at a maximum length of 0.36 mm missed the face tolerance at 0.03521 mm. A maximum length of 0.32 mm exceeded the 150,000-cell budget on the HXT seed and the 175,000-cell budget on the native seed. The 0.375 mm native-seed setting passed both geometry and 0.1% elasticity. Its maximum sampled face distance was 0.01919 mm, versus 0.00979 mm for direct HXT at 0.29 mm.

The deliberately corrupted bevel seed merges its narrow face tag into face 1. Adaptation rejected that seed at the physical-geometry check. On the crossed bores, grid 16 missed the 0.035 mm limit at 0.03984 mm. Grids 18, 20, 22 and 24 could not assign a unique support to every surface triangle. Grid 28 failed the orientation check. Grid 32 passed the geometry checks with 349,632 tetrahedra and 0.00826 mm sampled face distance. Its early quadratic export failed. The verified grid-32 result measures geometry only. The regression test exercises independent physical mask bits and midside parameter coordinates through VTKHDF.

On the ported shell, grid 32 missed the 0.025 mm face tolerance at 0.03264 mm. Grid 48 passed with 147,671 tetrahedra and a wall thickness of 0.198945–0.200967 mm. HXT with 48 curvature segments passed with 7,412 tetrahedra and 0.190866–0.206042 mm. Starting with the finer 11,745-cell HXT seed, native remeshing reduced the count to 4,195. Thickness then ranged from 0.187522 to 0.211254 mm, compared with 0.194633–0.205612 mm on the seed. All ranges cover the same 287 rays.

## What the checks cover

- Every successful volume has positive cell orientation, one connected material component, a closed oriented skin, matching interior faces and the CAD shell topology. The signed volume limit is 1%. The worker records tetrahedral, surface and CAD-edge triangle shape distributions on the final coordinates.
- Face distance uses mesh vertices, edge midpoints and triangle centroids against their tagged trimmed faces. The reverse direction samples the trimmed CAD parameter domain and trim edges. These are sampled distances in mm. The three planar fixtures use a 10⁻⁶ mm face limit. The final planar comparisons require relative area error ≤10⁻⁶ on **each** face.
- The crossed bores require ≤0.035 mm face distance, ≤2.5% area error on each trim, the four connected arcs, and ≤0.035 mm junction and two-way crease error. The reverse check samples 720 points on each exact ellipse. The forward check compares crease vertices and edge midpoints with analytic points on the ellipses.
- The ported shell requires ≤0.025 mm face distance and ≤3% area error per face. Each selected radial probe away from the aperture must hit both tagged walls exactly once within numerical tolerance. The allowed sampled thickness range is 0.18–0.22 mm.
- All successful routes preserve CAD face adjacency and pass VTKHDF skin readback. The cubic solves enrich Tet4 to straight-sided Tet10 and check the quadratic connectivity, mapping and exported metadata. The archive records nodes, free unknowns, assembly and solve times, generation time and worker peak memory.
- Configuration snapshots identify the release extension, numerical software and settings for each phase. All measurements used x86-64 Linux on an AMD Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB OS-visible RAM. Gmsh 4.15.2 used one thread and seed 1. Per-case settings override the shared driver defaults in the configuration snapshot, including sweep height, layer count, curvature segments and corner size. Other machines remain unmeasured. Audited times include generation, export, geometry checks and any FEA. Remeshing starts from a saved seed, so its reported generation and audited times exclude seed creation.

Two fine HXT meshes developed inverted tetrahedra when the benchmark applied the vertex grading after 3D meshing. Two graded Gmsh sweeps on the V-notch missed the planar CAD distance limit. Those workers have geometry results only. The selected Gmsh sweep controls apply a spacing field during cap generation.

The original corpus covers periodic TPMS, sweeps, fillets, lofts, cavities and narrow ligaments. This extension covers watertight, single-material CAD, Tet4 generation and nonperiodic Tet4 seed adaptation. Arbitrary freeform B-rep remeshing without supplied fields, contact assemblies, nonmanifold inputs, and remeshing imported triangle, quad or hex meshes each need separate fixtures. Periodic and anisotropic seed adaptation also remain open. [Earlier CAD coverage](../generalization/study.md) · [Earlier low-error FEA](../generalization/low-error.md)

All 189 workers have a recorded outcome. All 32 confirmation cases passed. The previous stair control reproduced its 1,584 tetrahedra and 0.399% quadratic energy error. All 11 release fixtures matched their archived numerical metrics. The Python suite passed 594 tests with 17 skips. Both CAD generators reproduced their exchanges and manifests byte for byte.

## Replay

From the repository root, use the release extension with the I/O extra and the solver environment from the [CAD study](../generalization/study.md#measurement-and-replay). Install scikit-fem 12.0.2 for the independent corner tests. The CAD writer uses cadquery-ocp-novtk 7.9.3.1.1.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
python -m benchmarks.cad.features.generate
(cd benchmarks/cad/features && sha256sum -c SHA256SUMS && sha256sum -c SEED-SHA256SUMS)
archive=benchmarks/cad/features/2026-12-04-features.json
qrun -l 'Replay CAD feature comparisons' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py "$archive" confirmation.json --phase confirmation
python -m pytest -q tools/tests/test_cad_feature_challenges.py
```

| Saved STEP seed | Generation settings | Tet4s |
| --- | --- | ---: |
| Short bevel, native | Lattice prism, 0.8 mm | 1,166 |
| Short bevel, HXT | 0.8 mm | 716 |
| Short bevel, wrong label | Native seed with the smallest-area face relabeled as face 1 | 1,166 |
| Crossed bores, native fields | 16 × 16 × 16 grid, snap and optimization disabled | 46,240 |
| Crossed bores, HXT | 0.8 mm, 32 curvature segments | 21,205 |
| Ported shell, HXT | 0.55 mm, 64 curvature segments | 11,745 |

The worker checks the source CAD and seed hashes before adaptation. Each phase stores its inputs and one outcome per attempted worker, including missed tolerances, invalid meshes and the historical export failure. The coverage phase used the driver at `9ed6e316`. Early exploratory phases used evolving scripts and weaker checks. The `confirmation`, `strict`, `finalists` and `repeat` phases use the committed runner at `b67ac4b6`. [Settings, results, hardware and validation](2026-12-04-features.json) · [Seed digests](SEED-SHA256SUMS)

The follow-up compares local sizing at both singular edges and tighter geometric limits on the crossed bores and thin shell. [Reentrant sizing and remeshing measurements](reentrant-sizing.md)
