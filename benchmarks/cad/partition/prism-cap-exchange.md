# Why the notch cap changes across exchanges

On build `2400adc9`, the pinned release notch at 4 mm has 22 boundary points in both formats. STEP produces 90 cap triangles and IGES produces 88. Align the first sampled edge and the largest coordinate difference is 1.94e-9 mm. Replacing just STEP vertex 4 with its IGES counterpart moves it by 9.80e-10 mm and produces 88 triangles. Substituting any of the other 21 vertices individually preserves the count. The wall segments, tags, area limit and layer count are identical.

The difference starts in the cap. A direct trace of Spade 2.15.1's constrained Delaunay bulk load on the two aligned boundaries gave 57 undirected edges each, with 13 edge pairs unique to each format before refinement. The near-collinear wall samples and circular rim admit numerically sensitive triangulations. The trace localizes the variation to the initial triangulation and its subsequent area refinement. It does not identify a unique interior edge flip responsible for the final count. Rotating the sampled basis by 0.37 radians with the inverse physical transform preserved the fine native counts on all six exchanges.

The independent rotation also crosses an arc subdivision threshold. Its IGES semicircle measures 4.7123889803846915 mm versus 4.71238898038469 mm in STEP. At radius 1.5 mm the default 24-segments-per-circle spacing gives 13 intervals in IGES and 12 in STEP after ceiling. That single extra interval changes the fine IGES mesh by 17 cap triangles.

## Solver consequences

The 1.125 mm trial subtracts eight floating-point units in the last place from the circular subdivision ratio before ceiling. On independent IGES it restores 12 intervals. At three layers the cap falls from 299 triangles to 282, matching STEP. Minimum cap mean ratio drops from 0.522 to 0.511, while the fifth percentile rises from 0.731 to 0.776. The first percentile of tetrahedron corner mean ratio rises from 0.334 to 0.390. Both release exchanges and both plate meshes retain their baseline counts and errors.

| Independent IGES, 1.125 mm | Free DOFs | Energy error | Assembly / solve (s) | Pipeline (s) | Sampled two-sided distance (mm) |
|---|---:|---:|---:|---:|---:|
| Native baseline | 8,250 | 0.467% | 0.556 / 0.065 | 2.217 | 0.0000525 |
| Native arc trial | 7,755 | 0.455% | 0.537 / 0.062 | 2.138 | 0.0000150 |
| Gmsh | 4,920 | 0.714% | 0.383 / 0.028 | 1.770 | 0.000836 |

Integrated volumes are 369.862933, 369.862971 and 369.865373 mm³ respectively. The exact solid has volume 384 − 4.5π mm³. All eight labels survived VTKHDF readback. The target is 0.5% energy error with at most 0.015 mm sampled geometry error. Gmsh at the same nominal spacing misses the energy target on all four rotated notch exchanges. The earlier [fixed-error comparison](notch-cap-spacing.md) includes a passing 0.9 mm Gmsh control.

The 4 mm trial adds a first-edge coordinate frame and rounds cap coordinates to 1e-8 mm before triangulation. It yields 88 triangles on all four notch exchanges. The frame alone retained the 90/88 release difference. On the coarse plate, rounding to 9, 8 and 7 decimal places produced 118, 118 and 110 triangles respectively, versus 114 before rounding. Only the eight-place combined trial went through the solver.

On the plate the combined trial costs 606 free DOFs versus 582, and energy error rises from 3.699% to 3.801%. The first-percentile tetrahedron mean ratio falls from 0.08433 to 0.08392. Face adjacency and all seven tags pass. Both native STEP meshes measure 356.04754 mm³ and 0.01283 mm maximum sampled boundary distance. The 4 mm Gmsh plate has 462 free DOFs and 2.785% error, but its 0.17074 mm boundary distance fails the plate worker's geometry check. All coarse notch routes miss the 0.5% energy target. These results support keeping coordinate rounding experimental. The arc-only result applies to the tested default rim spacing; explicit chord tolerances and other radii need separate evidence before adopting it.

## Measurement and replay

The [fine](2026-12-01-cap-roundoff.json) and [coarse](2026-12-01-cap-coarse.json) records retain all 36 fresh solver workers, including misses, and independent corner-shape measurements. Times are single observations on one Ryzen 7 7730U with 16 logical CPUs and 31,715,784 KiB usable RAM, Ubuntu 26.04.1 x86_64. Other hosts are pending. The host has no outgoing job route. Each JSON records the input SHA-256, counts, generation, assembly, solve, memory, final-coordinate geometry and energy checks.

The notch uses curved Tet10, exact cubic displacement on the entire exterior, linear body force, E = 2.5 MPa and ν = 0.25, with the independent analytic-solid energy integral described in [the layer study](notch-layers.md). Plate uses the existing cubic worker with straight-sided Tet10 and its affine-cell exact energy integral and 10% target. Native layers at 4 and 1.125 mm are 1 and 3 for the notch, 1 and 4 for the plate. Gmsh 4.15.2 uses Delaunay, seed 1 and default rim sampling. Each row compares equal nominal sizing. Cap and tet mean ratios use corner coordinates. The notch solver also checks curved Jacobians and signed volume.

Use the layer study's single-thread environment and independent rotation generator. From the pinned build, run the single-point reproduction with the unmodified extension and profile reader.

```sh
python demos/solver/cad_prism_cap_exchange.py
```

For the fine trial apply [the arc patch](../../../demos/solver/cad_prism_arc_roundoff.patch) to a separate copy of the baseline Python package. For the coarse trial also apply [the frame patch](../../../demos/solver/cad_prism_cap_frame.patch). Select that copy on PYTHONPATH. Both patches use the baseline native binary. Run these workers through the shared queue, using release or holdout, step or iges, and prism or gmsh. Use 4/1 or 1.125/3 for the native notch setting and the bare size for Gmsh.

```sh
python demos/solver/cad_notch_layers.py "$HOLDOUT_FIXTURES" "$OUTPUT" --case "$SHAPE" "$EXT" "$ROUTE" "$SETTING"
python demos/solver/cad_prism_cap_probe.py "$CAD_PATH" "$SIZE"
python demos/solver/cad_prism_shape.py "$CAD_PATH" "$SIZE" "$ROUTE"
```

For plate use the same size and the existing solver worker with the solver demos on PYTHONPATH.

```sh
python -c 'from cad_cubic import evaluate; import json,sys; print(json.dumps(evaluate("plate."+sys.argv[1], sys.argv[2]+"10", 0, 0, frame_study=True, size_mm=float(sys.argv[3]))))' "$EXT" "$ROUTE" "$SIZE"
```

## Adopted default arc count

On the pinned cbf87792 reader, the independent IGES export reproduced 13 notch intervals and 299 cap triangles. The corrected reader allows eight ULPs on the default angular subdivision count and still enforces the requested size and any explicit sag. Rust consumes the sampled segments directly. The cap coordinates and triangulation algorithm use the original path.

A fresh run on the configuration above used the same independent IGES hash, 1.125 mm size and three layers. The solver read all eight boundary labels. With 12 notch intervals it used 2,538 Tet10 cells and 7,755 free DOFs. The minimum corner tet mean ratio rose from 0.27753 to 0.29623, while the minimum cap mean ratio fell from 0.52181 to 0.51110. The minimum sampled curved Jacobian ratio was 0.71332. The relative energy error was 0.45535%, sampled boundary distance was 0.00001497 mm and signed volume was 369.862971 mm³. Assembly took 0.522 s and solve took 0.057 s in this single run. Other machines remain pending.
