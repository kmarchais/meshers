# Local sizing at reentrant edges

A 270° L-corner and a 330° V-notch concentrate heat flux along the extrusion edge. The exact solution varies in the cap plane and is constant through the thickness. Each mesher sweeps a single layer. Both must meet the same relative thermal energy error, retain every face label, and pass the CAD and solver-readback checks. The analytic solution, boundary conditions and sampling rules are in the [feature study](README.md#heat-flow-at-the-two-corners).

For a polygonal prism, Meshers can identify the reflex vertices of the material in the imported cap wires. It grades the two incident trims and refines the constrained cap triangulation near each vertex. The target grows linearly from the tip spacing to the bulk spacing. The cap optimizer moves interior sites while fixing the trims. The earlier native benchmark used a coordinate warp specific to the outer square. The new option also applies to oblique extrusions and to corners of holes.

```python
import meshers

mesh = meshers.generate_cad(
    "benchmarks/cad/features/reentrant-corner.step",
    method="prism",
    size=0.35,
    axial_layers=1,
    reentrant_sizing=(0.008, 0.32),
)
```

The pair specifies the tip spacing in mm and the growth in mm/mm. The Gmsh sweep receives the same radial size law, with an independent search over its parameters. Each table entry uses a measured setting. The search covers a finite grid.

## Measured times

**Mesh** is the generation timer inside the chosen route. On a direct CAD route this includes loading and meshing the shape. On a remesh it includes loading, checking and adapting the pinned seed. Creating that seed is a separate operation.

**Audited** is the worker's elapsed time from the call to the meshing route through VTKHDF skin write/read, topology, sampled two-way CAD distances, per-feature checks and any FEA. The FEA portion includes enrichment and readback where applicable, assembly, solve and reference-error evaluation. Input hashing, the initial CAD inventory, process startup and queue time precede this timer. The archive's `mesh_audit_s` is the elapsed time through the geometry checks minus generation. The shell's audited time ends after the geometry checks.

## Corner results at a 2% error limit

The table gives medians of three isolated STEP runs per setting. The second pass reversed the route order. Counts and errors repeated across all three passes. Timing columns have separate medians.

| STEP case | Route | Tet4s | Energy error | Free DOFs | Mesh (s) | Audit only (s) | Assemble (s) | Solve (s) | Audited (s) | Peak (MiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L | Meshers, prior warp | 10,686 | 1.988% | 3,488 | 0.035 | 2.212 | 0.019 | 0.014 | 2.283 | 456 |
| L | Gmsh, prior sweep | 7,992 | 1.629% | 2,636 | 0.071 | 1.682 | 0.016 | 0.011 | 1.805 | 470 |
| L | Meshers, local | 5,958 | 1.982% | 1,958 | 0.013 | 1.277 | 0.011 | 0.007 | 1.327 | 451 |
| L | Gmsh, radial sweep | 5,496 | 1.990% | 1,840 | 0.059 | 1.172 | 0.010 | 0.008 | 1.266 | 468 |
| V | Meshers, prior warp | 44,427 | 1.818% | 14,632 | 0.042 | 9.650 | 0.068 | 0.085 | 9.867 | 501 |
| V | Gmsh, prior sweep | 31,983 | 1.610% | 10,584 | 0.267 | 6.977 | 0.056 | 0.063 | 7.422 | 506 |
| V | Meshers, local | 18,915 | 1.892% | 6,264 | 0.023 | 4.224 | 0.033 | 0.030 | 4.329 | 467 |
| V | Gmsh, radial sweep | 15,435 | 1.942% | 5,104 | 0.129 | 3.503 | 0.027 | 0.024 | 3.713 | 480 |

Local sizing cut the native count by 44% on the L and 57% on the V. On the V the error rose from 1.818% to 1.892%, within the 2% target. Gmsh's radial field also reduced its counts. Native generation was 4.5 times faster on the L and 5.6 times faster on the V than the radial Gmsh sweep. Gmsh finished both audited runs sooner and used fewer free unknowns.

For the L, the selected (bulk mm, tip mm, growth mm/mm) was (0.35, 0.008, 0.32) in Meshers and (0.48, 0.002, 0.21) in Gmsh. Applying the native L setting directly to the V gave 3.205% error, and transferring the selected Gmsh L setting gave 2.885%. Both needed different sizing on the V. The selected V setting was (0.25, 0.0025, 0.17) on both routes.

The finer tips produced long thin tetrahedra through the 1 mm thickness. Fifth-percentile native tetrahedron MMG scores fell from 0.00341 to 0.000645 on the L and from 0.000695 to 0.0000607 on the V. Higher is better. The radial Gmsh sweep gave 0.0000631 and 0.000173 respectively. Its fifth-percentile CAD-edge triangle scores were 0.020 and 0.050, versus 0.243 and 0.078 for Meshers. The earlier unconstrained 3D HXT result scored 0.460 on V tetrahedra at much higher cell count. These thermal cost comparisons apply to a load constant along the extrusion.

Both selected native settings passed the CAD and 2% heat-flow checks on IGES. The IGES V used 19,269 Tet4s at 1.882% error. At a separate 1.6% STEP limit, native used 9,876 cells on the L (1.571%) and 32,040 on the V (1.570%). Gmsh used 9,408 (1.447%) and 27,726 (1.479%). Neither radial-field screen found a setting under 1% on these corners.

An independent scikit-fem P1 assembly reproduced the 1,958 and 6,264 free DOFs of the selected native STEP meshes. Direct order-18 volume quadrature gave 1.9823381% and 1.8916457% energy error. Both agreed with the benchmark’s boundary-flux evaluation to within 2 × 10⁻¹³ in relative error units. Order 10 agreed with order 18 to within 2 × 10⁻¹⁰.

## Oblique hole under a smooth elastic load

The oblique prism has a triangular through-hole and a manufactured cubic displacement field. Uniform material, prescribed displacement and body force follow the [quadratic CAD study](../generalization/low-error.md). The independently checked mesh must meet 0.5% relative elastic energy error. The initial 1.5 mm plain prism gave 1.152% with 342 Tet4s on both exchange files. Refining the three hole corners with (0.12, 0.25) used 8,487 cells and gave 0.596% on STEP. IGES needed 8,613 and gave 0.580%. The STEP fifth-percentile tet quality fell from 0.605 to 0.019. All four passed the geometry checks and missed the FEA target.

At 0.90 mm bulk spacing, the plain prism narrowly missed at 0.503%. A milder (0.45, 0.65) field passed on STEP and IGES. On STEP, Meshers used 1,656 cells at 0.467% error and HXT used 2,781 at 0.495%. The native tet fifth percentile was higher (0.514 versus 0.420), while HXT's CAD-edge triangle fifth percentile was higher (0.908 versus 0.815). The existing lattice prism still used the fewest cells tested, 1,387 at 0.497%. A plain 0.80 mm prism also passed with 1,740 at 0.431%. The milder settings were selected after measuring this load.

![Visible boundary triangles on the oblique through-hole, viewed from the same direction](oblique-hole-comparison.png)

| Oblique hole, STEP | Free DOFs | Mesh (s) | Assemble (s) | Solve (s) | Audited (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers, moderate local sizing | 4,998 | 0.013 | 0.104 | 0.032 | 0.419 | 468 |
| Gmsh HXT | 6,819 | 0.050 | 0.175 | 0.042 | 0.798 | 493 |

The timings are medians of three runs. With the same controls on IGES, Meshers gave 0.462% in 0.412 s audited, and HXT gave 0.492% in 0.765 s. HXT used its recorded IGES sewing step.

## Remeshing curved walls

The crossed bores use the same manufactured quadratic elasticity problem and the ported hemisphere uses the same 287 wall-thickness probes as the [original feature study](README.md#remeshing-against-the-physical-surfaces). Meshers adapts the pinned, physically tagged Tet4 seed with the analytic surfaces supplied by the fixture. The bore seed comes from the native grid-16 field mesh. The shell seed comes from HXT at 0.55 mm with 64 curvature segments. Direct HXT reads the STEP solid. Creating the saved seeds previously took 0.191 s for the bores and 0.292 s for the shell. Seed creation is outside the remesh timers.

The bore checks require a maximum sampled face deviation of 0.010 mm, a junction and two-way ellipse deviation of 0.020 mm, and at most 0.1% elastic energy error. The earlier native setting missed the tighter face limit at 0.01919 mm. With a 0.010 mm adaptation tolerance and a 0.380 mm maximum length, the native result measures 0.00800 mm on the faces and at most 0.00822 mm on the junctions and ellipse probes. The corresponding HXT control at 0.29 mm gave 0.00979 and 0.00909 mm. Two neighboring native settings at maximum lengths of 0.382 and 0.385 mm missed the FEA limit at 0.10010% and 0.10016%. The archive retains both.

| Crossed bores, STEP | Tet4s | Energy error | Free DOFs | Mesh (s) | Assemble (s) | Solve (s) | Audited (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers, native seed | 64,023 | 0.09996% | 227,451 | 0.731 | 3.110 | 2.963 | 11.959 | 1,340 |
| Gmsh HXT | 77,690 | 0.09764% | 267,054 | 0.399 | 4.058 | 4.916 | 15.519 | 1,533 |

Each row uses three STEP timings. The lower node count cut native assembly and solve time enough to cover the slower remeshing step. HXT achieved slightly lower energy error and better fifth-percentile CAD-edge triangles (0.927 versus 0.782). Native gave better fifth-percentile tetrahedra (0.585 versus 0.462).

The shell requires a maximum sampled face deviation of 0.012 mm and a thickness of 0.194–0.206 mm at every selected ray. The earlier native mesh of 4,195 tetrahedra reached 0.01800 mm sampled face deviation. At 0.008 mm adaptation tolerance the new remesh passed with 8,063 cells and a wall of 0.19494–0.20556 mm, but took 53.1 s to generate. Two 0.005 mm trials exceeded the 120 s worker limit. The direct HXT control passed with 11,745 cells, a 0.19463–0.20561 mm wall and a 4.11 s audited time. This shell measures geometry only.

Using one adaptation iteration, a 0.65 mm maximum length and 0.0103 mm geometry tolerance gave the fastest passing shell remesh tested. It took 4.02 s to generate and 6.47 s audited with 7,849 cells and a wall of 0.19492–0.20541 mm. The corresponding HXT generation time was 0.311 s. Native reduced the count and maximum sampled wall deviation but remained slower at this tighter target. These shell timings are single observations.

## Ported-shell elasticity and time to solution

The original shell trial checked wall thickness and CAD geometry. For the follow-up, both selected STEP meshes received the same straight-sided Tet10 elasticity problem as the crossed bores. The material has Lamé constants λ = μ = 1 MPa. Every boundary node receives the exact displacement **u = (10⁻⁴x³, 0, 0)** mm and the body force is **(−18 × 10⁻⁴x, 0, 0)**. The relative strain-energy error limit was 0.5%. The norm compares the numerical and exact fields on each polyhedral volume. The original CAD, tag, volume and 287-ray wall-thickness checks still apply.

| Ported shell, STEP | Tet4 parents | Free DOFs | Energy error | Mesh (s) | Tet10 setup (s) | Assemble (s) | Solve (s) | Time to solution (s) | Audited (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers, saved HXT seed | 7,849 | 16,083 | 0.05566% | 3.958 | 0.044 | 0.450 | 0.045 | 4.502 | 6.871 |
| Gmsh HXT, direct CAD | 11,745 | 24,981 | 0.05484% | 0.300 | 0.056 | 0.583 | 0.093 | 1.045 | 4.871 |

Three pairs of isolated workers ran in forward, reverse and forward route order. Times are medians. A separate scikit-fem P2 assembly with a direct solve reproduced both free-DOF counts and both relative errors within 2 × 10⁻¹⁴. This load verifies global displacement discretization. Pressure-driven stresses at the port and shell buckling need their own loads and references. All 11 release fixtures reproduced their numerical metrics on the same release extension. [Shell workers, input hashes, configuration and independent checks](2026-12-04-shell-fea.json)

**Time to solution** sums the recorded mesh generation, element setup, assembly and solve stages for each worker before taking the median. Element setup includes the measured Tet10 readback where applicable. Independent CAD audits and post-solve reference comparisons belong to the separate audited total. The shell remesh uses an existing seed. Creating it from CAD previously took a further 0.292 s, before storage.

The heatmap compares the same selected settings across eight geometries. Both routes meet the geometry and load-specific error limits, including the ligament stress limit where specified. Rank these runs by time to the accepted solution. Retain edge-triangle scores to diagnose local geometry or solver problems. A global energy norm alone cannot qualify a local peak stress. The archived studies also retain attempts that missed the limits or timed out. [Interactive cost and quality heatmap](solver-costs.html)

To replay the shell from the repository root, use the same release build and single-thread environment as the corner study.

```bash
qrun -l 'Replay ported-shell elasticity' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py benchmarks/cad/features/2026-12-04-shell-fea.json shell-results.json --phase shell
```

## Verification

The full Python suite passed 597 tests and skipped 17. The core release suite passed 135 tests with one ignored. Clippy passed for the core and bindings. All 11 release fixtures reproduced their stored numerical metrics. A worker launched from the archive reproduced the complete L-corner geometry audit and energy error. The archive retains all 88 full workers, including 15 tolerance misses and two timeouts, alongside 112 FEA-only screens and 42 exploratory trim-only measurements.

## Replay

Use the release build and the environment described in the [original study](README.md#replay). The archive stores every setting and outcome, the input and seed digests, configuration and numerical settings for each full run, and the earlier FEA-only screens. Times use the Mini's Ryzen 7 7730U CPU, one thread and x86-64 Linux. Other configurations await measurement.

```bash
archive=benchmarks/cad/features/2026-12-04-reentrant-sizing.json
qrun -l 'Replay locally sized CAD prisms' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py "$archive" confirmation.json --phase confirm
```

[Measured settings and results](2026-12-04-reentrant-sizing.json)

## Faster ported-shell repair

On the pinned shell, eight constrained optimizations accounted for 3.70 s of a 3.96 s remesh. One moved a 36-vertex neighborhood and took 2.57 s. Meshers now tries moving the three vertices of a failing face first. It checks every incident tetrahedron for orientation and quality and every incident boundary facet for sampled distance. If the face cannot move within those limits, the two-ring repair runs from the original coordinates.

| Ported shell | Mesh (s) | Through solve (s) | Audited (s) | Energy error |
| --- | ---: | ---: | ---: | ---: |
| Previous Meshers, saved HXT seed | 3.958 | 4.502 | 6.871 | 0.05566% |
| Meshers, saved HXT seed | 0.277 | 0.830 | 3.321 | 0.05566% |
| Fresh HXT seed + Meshers | 0.566 | 1.093 | 3.542 | 0.05566% |
| Gmsh HXT from STEP | 0.306 | 1.087 | 4.930 | 0.05484% |

Reusing the seed reduced mesh generation by 14.3× versus the previous Meshers build. It also cut time through solve by 24% versus direct HXT. From STEP, fresh HXT plus adaptation took 0.566 s to mesh versus 0.306 s for HXT alone. The smaller adapted system brought the two through-solve medians within 6 ms.

Each current row is the median of three isolated, single-thread workers on the Ryzen 7 7730U. Each route ran once in each position. The fresh-seed timer includes generating the seed from STEP and adapting it in memory. Both Meshers routes returned 7,849 tetrahedra and 16,083 free DOFs. Direct HXT returned 11,745 tetrahedra and 24,981 free DOFs. The connectivity and CAD tags match the earlier Meshers result. The vertex coordinates changed.

The Meshers shell had a maximum sampled two-way CAD distance of 0.00938 mm, up from 0.00935 mm and within the 0.012 mm limit. Fifth-percentile tetrahedron quality stayed at 0.535. All 287 wall probes were within the required 0.194–0.206 mm interval. The independent scikit-fem Tet10 solve reproduced the energy errors of both meshes. These errors measure the manufactured displacement field on the polyhedral domains. Local port stresses and buckling remain unmeasured.

The crossed-bore and short-bevel holdouts reproduced their previous geometry audits and FEA errors. Each holdout below ran once with its archived settings. The 0.005 mm shell trials used the original 120 s worker limit.

| Geometry | Adaptation tolerance (mm) | Max edge setting (mm) | Previous mesh time | Current mesh time | Current result |
| --- | ---: | ---: | ---: | ---: | --- |
| cross-bores | 0.01 | 0.38 | 0.736 s | 0.709 s | ok |
| short-bevel | 1e-06 | 0.4 | 0.116 s | 0.115 s | ok |
| ported-shell | 0.008 | 0.65 | 53.124 s | 25.287 s | ok |
| ported-shell | 0.005 | 0.65 | timeout | 120 s timeout | timeout |
| ported-shell | 0.005 | 0.5 | timeout | 120 s timeout | timeout |
| ported-shell | 0.012 | 0.65 | 0.629 s | 0.291 s | outside wall thickness tolerance |

Two cheaper seeds used 0.6 mm HXT sizing and the original Meshers adaptation settings. Each row is a single worker. Failed geometry checks stop the worker before FEA.

| Curvature segments | From STEP | Mesh (s) | Through solve (s) | Energy error | Result |
| ---: | --- | ---: | ---: | ---: | --- |
| 48 | HXT | 0.209 | — | — | outside feature tolerance |
| 48 | HXT + Meshers | — | — | — | rejected |
| 56 | HXT + Meshers | 44.732 | — | — | outside wall thickness tolerance |
| 56 | HXT | 0.271 | — | — | outside feature tolerance |

The release suites passed 136 Rust and 597 Python tests, with one Rust test ignored and 17 Python tests skipped. All 11 release fixtures matched their pinned numerical results. Other machine configurations await measurement. [Timing and accuracy heatmap](solver-costs.html#shell) · [Workers, geometry audits and configuration](2026-12-04-shell-repair.json)

```bash
qrun -l 'Replay ported-shell repair' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py benchmarks/cad/features/2026-12-04-shell-repair.json shell-results.json --phase comparison
```

## Faster crossed-bore remeshing

At the original settings, the optimized core reproduced the point coordinates, tetrahedra, skin triangles, face tags and constraint masks byte for byte. Across three remeshes the median fell from 0.718 s to 0.443 s. Meshers now enumerates edges from vertex incidence, propagates sizes from finer vertices, and stops evaluating quality or wall-distance alternatives once they cannot change the decision. A trial that rewrote the MMG quality formula changed the connectivity and was discarded.

| Crossed bores | Tet4 parents | Mesh (s) | Through solve (s) | Audited (s) | Energy error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous Meshers, saved native seed | 64,023 | 0.731 | 7.090 | 11.959 | 0.09996% |
| Two passes, saved native seed | 64,023 | 0.415 | 6.638 | 11.508 | 0.09971% |
| Two passes, fresh native seed | 64,023 | 0.554 | 6.783 | 11.614 | 0.09971% |
| Direct Gmsh HXT | 77,690 | 0.384 | 9.585 | 15.278 | 0.09764% |

Each table row gives the median of three isolated single-thread workers on the Ryzen 7 7730U. Each screening setting below ran once. The two-pass setting kept the 0.38 mm maximum edge length and omitted the final smoothing pass. The fresh route generated the grid-16 native seed from the fixture's implicit cylinders and restored the STEP face tags. The saved route read the pinned 46,240-tet seed. Both returned the same full geometry audit and energy error. Direct HXT read the STEP file with 0.29 mm sizing and 24 curvature segments.

The two-pass mesh had 227,451 free DOFs, compared with 267,054 for HXT. Its maximum sampled face deviation was 0.00799 mm against a 0.010 mm limit. Both four-way junctions survived. Junction error was 0.00370 mm, and the two sampled ellipse distances were 0.00835 and 0.00798 mm within the 0.020 mm limit. Omitting final smoothing moved fifth-percentile tet quality from 0.585 to 0.583 and CAD-edge triangle quality from 0.782 to 0.785. The accurate simulation took 29% less time from a fresh native seed, including generation.

The 0.1% limit measures the global strain-energy error for the manufactured cubic displacement on straight-sided Tet10 cells. Local peak stresses at the bore intersections remain unmeasured. A separate scikit-fem P2 assembly and diagonally preconditioned CG solve reproduced both free-DOF counts and relative errors within 10⁻¹⁵ in relative error units.

With one adaptation pass and the original size gradation of 0.30, the energy error was 0.10336%. A 0.370 mm maximum length passed but grew to 168,217 cells. Tighter curvature sizing also produced passing meshes with longer solve times. Fresh native grid-15 and grid-17 seeds failed face tagging, and grid 19 failed orientation. The 0.225 gradation trial narrowly missed at 0.10006% error. The archive retains all settings, misses and rejections.

The ported shell and short bevel reproduced their previous geometry audits and FEA errors. An archive replay of the fresh native crossed-bore worker reproduced the geometry audit, 227,451 free DOFs and 0.09971% energy error. The release suites passed 136 Rust and 597 Python tests, with one Rust test ignored and 17 Python tests skipped, and Clippy passed with warnings denied. All 11 release fixtures reproduced their numerical metrics on the final release extension. Other hardware configurations await measurement. [Interactive cost comparison](solver-costs.html#bores) · [Worker records and accuracy checks](2026-12-04-crossed-bore-speed.json)

```bash
qrun -l 'Replay crossed-bore timing and elasticity' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py benchmarks/cad/features/2026-12-04-crossed-bore-speed.json crossed-bore-results.json --phase confirmation
```

To repeat the independent check, use the same release environment with scikit-fem 12.0.2. The script regenerates the selected saved-seed and HXT meshes, assembles elasticity in scikit-fem, and compares each free-DOF count and relative energy error with the timed worker's record.

```bash
qrun -l 'Check crossed-bore Tet10 energy with scikit-fem' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_cross_bore_reference.py
```
