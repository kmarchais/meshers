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

## Independent radial, angular and axial counts

Three radial cells, 56 around the bore and one through the height met the 1% bore-expansion target with 168 Hex8 cells, 448 nodes and 893 free DOFs. The error ranged from 0.984% to 0.988% across the two routes, two orientations and two exchange formats. This was the smallest passing grid tested. With three radial cells and 48 around the bore, both routes missed the target on every file (1.09% to 1.10%). Increasing the radial count to four at that same angular resolution passed on all four files.

The table gives medians of three fresh single-threaded workers per setting on the tilted IGES fixture. Counts are radial × angular × axial. Cold time runs from process launch through exit and includes imports. Generation starts after backend import and includes CAD setup, grid construction and validity checks. Readback includes writing both VTKHDF grids and reading them back.

| Route | Counts | Free DOFs | Bore error | Generation (s) | Readback (s) | Assembly (s) | CG (s) | Cold (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Meshers, 0.6 mm | 4 × 53 × 7 | 5,827 | 0.725% | 0.0165 | 0.0212 | 0.783 | 0.0858 | 2.011 |
| Meshers, explicit counts | 3 × 56 × 1 | 893 | 0.984% | 0.0082 | 0.0107 | 0.071 | 0.0153 | 1.202 |
| Gmsh, 0.6 mm | 4 × 56 × 7 | 6,157 | 0.693% | 0.0500 | 0.0226 | 0.843 | 0.0876 | 2.258 |
| Gmsh, explicit counts | 3 × 56 × 1 | 893 | 0.988% | 0.0400 | 0.0104 | 0.063 | 0.0140 | 1.283 |

At four radial cells and 56 around the bore, reducing seven axial layers to one preserved bore expansion to numerical precision on each file and route. The Lamé solution is uniform along the axis. The benchmark worker accepts explicit counts for this load case. Gmsh distributes the requested angular count among its seam-bounded sectors in proportion to arc length, rounding each sector and checking the total. Both routes certified positive Jacobians throughout every Hex8. The tilted readback recovered both connected seams, including their two cap endpoints on the one-layer grids.

Each of the 56 distinct combinations ran in a fresh worker. Eight additional workers repeated the tilted IGES timing comparison. The raw rows include all 16 failed trials, fixture hashes, boundary and pressure checks, signed-volume errors, wall sag, shape percentiles and peak memory. Other machine configurations remain pending because the benchmark host has no configured outbound access. [Directional trials and configuration](tube-directional-hex8.json)

To replay the example, append `meshers --counts 3 56 1` or `gmsh --counts 3 56 1` to the worker command above after the positional size. Explicit counts override that size.

## Axially varying manufactured elasticity

The optional `--axial` load uses the same material, Hex8 formulation, tagged caps and in-plane pins. In tube coordinates its exact displacement has only an axial component, $u_z=(p/E)z(1-z/H)$, with $p=1$ MPa. Both cap displacements in the axial direction vanish. The strain $e=(p/E)(1-2z/H)$ gives normal stresses $(\lambda e,\lambda e,(\lambda+2\mu)e)$ and zero shear. Equilibrium requires a constant axial body force density $2(\lambda+2\mu)p/(EH)$. On the two tagged walls the solver integrates the traction $\sigma n$ using its facet normals.

The reference work is the integral of stress times strain over the circular annulus, $(\lambda+2\mu)\pi(R_o^2-R_i^2)H(p/E)^2/3=0.080424772$ N mm. It includes the full work, twice the elastic strain energy. The measured work is the assembled load dotted with the solved displacement. Comparing against the circular domain includes the volume lost to the wall chords.

The fixed-count sweep holds two radial cells and 48 circumferential cells and varies the axial count. To replay, append `meshers --axial --counts 2 48 16` to the worker command above, or substitute `gmsh`. Each route reads the straight and tilted STEP and IGES fixtures. Each passing setting runs twice in fresh single-threaded workers. Geometry and equilibrium tolerances match the pressure study.

| Axial layers | Free DOFs | Relative work error across both routes and four files |
| ---: | ---: | ---: |
| 1 | 573 | 89.029–89.030% |
| 4 | 1,869 | 6.438–6.444% |
| 8 | 3,597 | 1.837–1.843% |
| 16 | 7,053 | 0.674–0.681% |

Sixteen layers was the first tested setting to meet the 1% work target on all eight route/file combinations. Its 1,536 cells used 2,448 nodes. Across eight passing workers per route, median cold time and peak process memory were 2.105 s and 483 MiB for Meshers, and 2.188 s and 501 MiB for Gmsh. Each repeat reproduced its first work value. All 24 coarse failures and 16 passing measurements include fixture hashes, boundary tags, signed-volume error, geometry quality, timings, peak memory and hardware. Other hosts remain pending because the benchmark host has no configured outbound access. [Axial convergence trials](tube-axial-hex8.json)

### Curved Tet10 on the same axial load

At the same work, volume and boundary-distance tolerances, a 4 mm Tet10 size reduced median cold worker time by 45% on the native route and 47% on the Gmsh route relative to the archived 16-layer Hex8 runs. Times cover generation, VTKHDF export and readback, assembly, CG, geometry checks and worker startup. Each median covers two fresh processes per route on each of the four exchange files. The Tet10 and Hex8 solvers use different assembly implementations, so the timings compare the complete routes.

| Route | Free DOFs | Maximum work error | Generation (s) | Readback (s) | Assembly (s) | CG (s) | Cold (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Native annular Tet10 | 1,005–1,869 | 0.00098% | 0.007 | 0.008 | 0.014 | 0.020 | 1.162 | 419 |
| Native annular Hex8 | 7,053 | 0.675% | 0.018 | 0.026 | 0.835 | 0.100 | 2.105 | 483 |
| Gmsh Delaunay Tet10 | 641–659 | 0.0258% | 0.018 | 0.007 | 0.010 | 0.012 | 1.149 | 426 |
| Gmsh transfinite Hex8 | 7,053 | 0.681% | 0.045 | 0.024 | 0.846 | 0.099 | 2.188 | 501 |

The Tet10 solve uses the readback coordinates and connectivity. It reconstructs the oriented Tri6 exterior, checks shared midside node identities, classifies both caps and walls in the local tube frame and applies the same cap constraints and in-plane pins as Hex8. It integrates the body load with the 14-point volume rule and wall traction with a 5 × 5 transformed Gauss rule. The geometry check integrates signed volume, certifies positive curved Jacobians by Bernstein subdivision and samples each tagged Tri6 as 16 linear facets in the two-sided CAD distance audit. The largest sampled distance was 0.0264 mm across both tested sizes.

To replay a worker, run `python demos/solver/cad_annular_tet10.py benchmarks/cad/fixtures/tube.step meshers 4` in the benchmark environment. Substitute `gmsh` for the pinned Gmsh 4.15.2 quadratic Delaunay route (seed 1, no sewing). Sizes 2 and 4 mm both passed in all 32 workers. Each repeat reproduced its work value. All fixture hashes and hardware snapshots match the Hex8 archive. Other machines remain pending because the Mini has no configured outbound access. [Tet10 worker results](tube-axial-tet10.json)

### Why the 4 mm native Tet10 count varied

On baseline `e4f78709`, both straight files imported at 4 mm. The tilted STEP
sweep measured 4.000000000003652 mm and the tilted IGES sweep measured
3.999999999994 mm. Rounding the height-to-size ratio upward gave STEP two axial
layers and IGES one. All four had one radial cell and 24 sectors. The independently
placed wall seams turn the radial columns slightly but add no columns.

The annular tetrahedral mesher now allows a sizing discrepancy of 1e-10 of a layer
before rounding upward. It sweeps through the full imported height. All four
4 mm cases used 144 Tet10 cells, 432 nodes and 1,005 free DOFs. A 3.999999 mm
size still required two layers in each file.

For a holdout, we regenerated the tilted STEP with the bore seam rotated by
1.193 radians in the fixture generator instead of 0.717. Across all five meshes,
the largest distance from an original seam endpoint to a mesh node was
2.47e-10 mm. All four face labels passed, the maximum sampled two-sided boundary
distance was 0.002706 mm, and the maximum relative signed-volume and axial-work
errors were both below 0.00098%. Lamé bore-expansion errors ranged from 0.358%
to 0.415%, within the 1% pressure tolerance. The follow-up ran on the Ryzen 7
7730U Linux configuration. The table above reports the original timings.
[Corrected sizing, geometry and both solver results](tube-axial-sizing.json)

## Nearly coincident tilted seams

On a7ca621c the public annular Hex8 route passed the 0.6 mm pressure test for bore seam rotations of 0, +0.00001, 2π − 0.00001 and 0.717 radians in both STEP and solid IGES. All eight grids used 4 radial, 53 angular and 7 axial cells. Each accepted a budget of 1,484 and rejected 1,483. Solver readback found eight connected nodes on each labeled wall seam. Bore expansion error stayed below 0.725% and the largest equilibrium residual was below 1.0 × 10⁻¹⁰ N.

The bore ring starts at its imported seam. Every ring has the same angular pitch. The outer ring rotates by the signed remainder of the seam difference modulo one pitch, which places one outer node on its own seam. Intermediate rings interpolate that rotation through the wall. A small or wrapped offset therefore changes the twist continuously near alignment without inserting a narrow angular sector. The final sector reuses the first node column. On the returned coordinates the lowest whole-cell Bernstein Jacobian bound exceeded 0.1013 mm³ across these cases.

Replay from the repository root with the archived solver dependencies and one BLAS thread.

```sh
PYTHONPATH=. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python demos/solver/cad_annular_seam_check.py
```

[Eight trials and machine configuration](tube-hex8-seams.json)

### Trim coordinates at the Tet failure separation

At the original 3 mm bore radius, Hex8 preserved the sign and magnitude of both +1.21 × 10⁻⁹ rad and its wrapped negative in STEP and solid IGES. The largest error in bottom seam separation relative to the imported trims was 9.7 × 10⁻¹³ rad. The probe reads all four OCC trim vertices on the source solid and again after exchange. It matches each imported vertex to a distinct returned node by Euclidean distance. The angular measurement projects the two bottom endpoints into the original fixture frame. The earlier pressure test checks connectivity through all seven layers.

Scaling the tube and target size to one tenth while retaining its world origin exposed a limit in IGES. The bottom separation measured 1.210 × 10⁻⁹ rad on the source, 0.822 × 10⁻⁹ after exchange and 2.301 × 10⁻⁹ on the mesh. Across the four endpoints, the largest source-to-import displacement was 0.795 × 10⁻⁹ mm and the largest import-to-mesh displacement was 1.366 × 10⁻⁹ mm. Both exceed the nominal bore arc displacement of 0.363 × 10⁻⁹ mm. Scaled STEP returned 1.197 × 10⁻⁹ rad. Solver acceptance alone misses this coordinate discrepancy.

All 12 native cases passed the exact budget, rejected one fewer cell, had positive whole-cell Jacobian bounds and met the archived pressure limits. They include a 0.1 mm wall and offsets on either side of π/53 by 1.21 × 10⁻⁹ rad. At those half-sector offsets the independent Gmsh transfinite route passed all four trials with 1,568 cells versus 1,484 native at the same target size. For the four near-zero trials its CAD partition produced four of eight expected blocks and stopped before meshing. The Gmsh fixture assumes the original radii and height. Only the native route ran the thin and scaled controls. Other hosts remain unverified.

Replay a case with `PYTHONPATH=. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python demos/solver/cad_annular_trim_probe.py scaled iges meshers`. The archive records angular separations in radians and maximum endpoint distances in mm. [All 20 trials](tube-hex8-trims.json)

### Why the scaled IGES bottom seam drifted

On revision `02656234`, the prism reader selected the physical top cap as the
base. Measured in the fixture frame, its imported vertices subtended 2.301264
nrad. The bottom vertices subtended 0.821885 nrad. Sweeping the top seam
straight down produced 2.301268 nrad at the bottom. The two recognized cylinder
axes coincided with the source axis at measurement precision. The reconstructed
cap center was 0.622 × 10⁻⁹ mm off-axis and its axis direction differed by
6.21 × 10⁻¹⁷ rad. In that frame the separation magnitudes were 2.677 and
1.198 nrad at the top and bottom respectively. Changing frames shifted both
measurements and preserved their 1.479 nrad difference.

The table gives distances from each imported vertex to the corresponding
3D rim endpoint and to the start of its trim evaluated on each support.
Units are 10⁻⁹ mm. OCCT reported 100 in these units for every vertex, edge,
cap and wall. The largest source-to-import vertex displacement was 0.795.

| Endpoint | 3D rim | Cap trim | Wall trim |
|---|---:|---:|---:|
| Inner bottom | 0.224 | 0.224 | 0.224 |
| Outer bottom | 0.203 | 0.203 | 0.203 |
| Inner top | 1.514 | 1.514 | 0.822 |
| Outer top | 1.216 | 1.216 | 0.763 |

The Hex8 grid now interpolates the two verified straight seam rails between
their own imported vertices before the whole-cell Jacobian check. All four
returned endpoints matched their imported coordinates exactly in 18 STEP and
IGES trials, including a translation, two additional rotation axes, a 0.717 rad
offset, wrapped offsets and both sides of the angular rounding tie. Exact cell
budgets reproduced the coordinates and budgets one cell smaller failed. The
VTKHDF pressure and labeled seam checks passed throughout. These endpoint errors
measure agreement with the exchanged topology. The CAD tolerances still bound
what can be inferred about the physical seam.

Scaled IGES used 1,484 cells and 5,827 free DOFs, with a minimum whole-cell
Jacobian bound of 0.000101377 mm³ and 0.725% expansion error. On the local
Ryzen 7 7730U run, generation took 0.014 s, readback 0.019 s, assembly 0.248 s
and the solve 0.070 s. The process high-water mark was 531 MB. These are
single-run costs. [Measurements for both caps and all 18 trials](tube-hex8-rail-endpoints.json)
