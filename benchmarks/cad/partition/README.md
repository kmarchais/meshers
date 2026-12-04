# Tetrahedral fans for partitioned STEP solids

This experiment targets the 21 trimmed B-spline faces of the Gmsh tutorial component. The [corpus study](../corpus/README.md) records the source hash, the prism rejection and two Gmsh volume meshes on the same STEP file. The second input is the pinned STEP tube with a 3 mm inner radius, a 5 mm outer radius and a 4 mm height.

## How the mesh is built

Open CASCADE cuts the original solid with axis-aligned planes. All pieces share one triangulation of each cut face. Each external triangle inherits the one-based source face index from OCC's split history. Vertices match across faces by OCC vertex ID or by position in the same OCC edge polygon. A coordinate check detects discrepancies before assembly.

For each piece, a four-variable linear program finds the point with the greatest minimum inward distance to the planes of its oriented triangles. The piece must have a positive distance to every plane. Meshers' Rust research driver joins that point to each triangle and checks the signed tetrahedron determinants. Around each anchor, every shell edge must have two opposite uses, and the sum of the oriented solid angles must be 4π. The driver rejects pieces without a visibility kernel. The experiment also checks each piece against its partition planes.

The ordinary scalar implicit cutter represents the entire wall with one field. That field has no way to identify a triangle spanning two trimmed faces. Partitioning keeps each triangle attached to its source face before generating tetrahedra.

## What qualifies

The [corpus audit](../../../tools/cad_corpus.py) rereads the original STEP file to measure both sampled distances separately on each trimmed face. Its topology and orientation checks apply to the final tetrahedra. The acceptance limits are 1% relative volume error and a maximum sampled boundary distance of 1% of the longest CAD extent.

The experiment compares the pairs of face tags meeting along boundary edges to OCC's edge-to-face adjacency. It also measures the shortest distance between the surface triangles and the entire line through the centre of the hole. OCC computes the reference distance between the solid and a segment extending past both ends. The tutorial uses the Y axis, and the tube uses the Z axis. For the tube, the [analytic fixture checks](../metrics.py) also test each triangle's tag and both boundary distances against the exact annulus.

## Replay

Install the repository development environment, `cadquery-ocp-novtk==7.9.3.1.1` for the geometry audit and the pinned Gmsh 4.15.2 wheel used by the corpus. Gmsh supplies the STEP bytes. OCC generates the surface fragments and the Rust example generates the volume cells. From the repository root, build the private example and run the benchmark in the shared compute queue.

```sh
cargo build --locked --release --example cad_partition_fan
qrun -l "Audit partitioned STEP volumes" --progress report --interrupt restart --check-start -- \
  python -m tools.cad_partition --output partition.json --mesh-dir partition-meshes
```

If Cargo uses a custom target directory, set `CAD_PARTITION_FAN` to the compiled executable. On queue hosts, make the Workbench `pueue_progress` module available to Python. Each accepted mesh archive contains float64 `points` in millimetres, zero-based `tetrahedra` and `surface` connectivity, and one integer `boundary_tags` value per surface triangle. Each worker has a 120-second limit. Linux reports the peak resident memory of the Python worker and its children separately.

## Results on the Ryzen 7 7730U

The 3 × 3 × 3 grid cut the tutorial component into 24 occupied cells. The resulting mesh has 788 nodes, 1,968 Tet4 cells and 1,528 exterior triangles. All 21 tags and all 44 distinct CAD face adjacencies survived. Each half of the long bore wall, faces 17 and 18, has 136 triangles. The full-axis clearance is 9.6100 mm in the mesh and 9.6469 mm in OCC. The signed volume is 18,408.53 mm³ against 18,384.50 mm³ in OCC. The mesh has one component and Euler characteristic zero. The [snapshot](2026-11-30.json) includes the sample counts, errors per face, hardware, software versions and source hashes.

| Tutorial route | Tet4 | Maximum sampled two-sided error (mm) | Volume error | MMG quality, minimum / median | STEP to arrays (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Meshers partition, 3 divisions per axis | 1,968 | 0.03861 | 0.131% | 0.00293 / 0.145 | 0.500 |
| Gmsh Delaunay, 3.0792 mm requested | 4,100 | 0.14138 | 0.519% | 0.133 / 0.721 | 0.211 |
| Gmsh HXT, 3.0792 mm requested | 3,818 | 0.14138 | 0.519% | 0.133 / 0.688 | 0.166 |

The native run took 0.603 s including the initial STEP eligibility and bounding-box inspection. Once generation started, the timer included the second import, all partition and meshing work, and the JSON transfer to the Rust example. The full generation, geometry audit and archive write took 3.49 s after input inspection. The auditing worker reached 438 MiB peak RSS.

The Gmsh observations come from the [pinned corpus snapshot](../corpus/2026-11-30-smoke.json). Each route passes the same geometry thresholds at its own discretization. In the fan mesh many small exterior triangles share a distant interior anchor. The bottom 5% of its tetrahedra have MMG quality at or below 0.0371.

On the analytic tube, grids with two, three and four divisions per axis passed every geometry check. The four-division mesh has 2,048 tetrahedra and zero mislabelled triangles. Its maximum analytic boundary error is 0.00804 mm and its signed volume error is 0.0935%.

### Tube pressure check

The [tube solver](../../../demos/solver/cad_tube.py) reads the four boundary tags and applies 1 MPa on the bore. Both ends slide in their planes, the outer wall is traction-free and three in-plane constraints remove rigid motion. The Tet4 formulation uses linear isotropic elasticity with Young's modulus 1,000 MPa and Poisson’s ratio 0.25. The Lamé plane-strain solution predicts a 0.521308 mm³ bore volume increase. All three conjugate-gradient solves converged. All missed the 1% bore-expansion target.

| Divisions per axis | Free displacement DOFs | Assembly (ms) | Solve (ms) | Expansion error |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 665 | 6.7 | 12.9 | 20.23% |
| 3 | 1,069 | 11.8 | 15.9 | 15.12% |
| 4 | 1,593 | 18.1 | 17.6 | 10.91% |

The snapshot records geometry acceptance in `status` and pressure acceptance in `tube_pressure.accepted`. These single runs cover the Mini CPU only. The t20 study below uses a manufactured displacement field.

### Rejected partitions

A single fan cannot fill either hollow solid. The best minimum altitude for an anchor was −9.6340 mm on the tutorial and −2.9903 mm on the tube. The tutorial's two- and four-division grids also failed the partition-plane check. In the first rejected cell, a tessellation node extended past the Z bound by 0.00000602 mm and 0.0000646 mm, respectively. Both exceed the 0.000001 mm allowance. The experiment keeps these failures because a fan extending into a neighbouring cell can overlap it.

An earlier pilot used infinite cutting planes. At three divisions on the tutorial, OCC produced eight pieces. Coning those shells produced 40 tetrahedral faces with more than two incident cells and 54.3% excess volume. At four divisions, OCC lost the history for source face 2. None of the four pilot settings produced a usable tube. Bounded tools and the cell-containment check caught these failure modes. The archived results above use rectangular cutting tools that extend one bounding-box diagonal on either side of the solid centre in each plane.

The experiment accepts these two pinned, single-shell STEP files. Each occupied cell must contain one solid with a visibility kernel. The method has no edge-length or shape-quality target. It runs before any adaptation and exposes its arrays through the research driver.

### Independent archive check

Run the following from the repository root with the pinned Gmsh wheel installed.
The corpus command regenerates both Gmsh rows at the original 3.0792 mm target.

```sh
step="$(python -c 'from tools.cad_corpus import _wheel_files; print(_wheel_files()[0]["tutorials/t20_data.step"])')"
python -m tools.cad_partition_verify "$step" partition-meshes/t20_data-3.npz
qrun -l "Compare Gmsh on t20" --progress report --interrupt restart --check-start -- \
  python -m tools.cad_corpus --case tutorials/t20_data.step --divisions 12 \
  --route gmsh-delaunay gmsh-hxt --output t20-gmsh.json
```

All four accepted archives had positive cell volumes. Oppositely oriented
interior faces cancelled exactly, leaving the labelled exterior. Integrating
the t20 exterior gave 18,408.526889 mm³, in agreement with the cell sum.
Adaptive OCC integration of the source gave 18,384.504524 mm³.

Of the 1,528 t20 triangle centroids, two were about 0.00039 mm closer to face
1 than to their assigned trimmed face (14 or 11). Each triangle has two
vertices on the common trim. Its third vertex lies on the assigned face,
0.06598 mm from face 1. This accounts for the nearest-face ambiguity at
those chords. All tube centroids were closest to their assigned face within
0.0000001 mm. Centroid checks supplement the two-sided samples in the snapshot.

The partition backend uses OCC for splitting and surface meshing, SciPy HiGHS
for the kernel, and the Rust example for the Tet4 fan. The comparison uses
Gmsh's surface mesh and its Delaunay or HXT volume algorithm. These are
single-host observations at common geometry acceptance limits and different
element counts. The production CAD dispatcher does not expose the fan.

The December 1 [partition replay](2026-12-01-replay.json) used the original
fan executable, identified by SHA-256. It reproduced the four accepted NPZ
files byte for byte and all four rejection reasons. The [Gmsh replay](2026-12-01-gmsh.json)
reproduced both cell counts and the 0.14138 mm maximum sampled error.

### Manufactured elasticity on t20

The acceptance criterion is at most 10% relative energy-norm error, subject
to the existing geometry and conformity checks. The solver uses linear Tet4
displacements and isotropic elasticity with λ = μ = 1 MPa. With coordinates
in mm relative to the STEP volume centroid, prescribe
**u** = (k(x² + y² + z²), 0, 0), k = 0.001/mm, at nodes on all 21 source
faces. The body force is (−10k, 0, 0) in N/mm³. Interior nodes remain free
in all three directions. Jacobi-preconditioned CG uses relative tolerance
1e−10 and absolute tolerance 1e−12.

The numerator integrates the squared strain error over the returned
tetrahedra. The four-point tetrahedral rule integrates this quadratic density
exactly. The denominator comes from adaptive OCC integration of the original
STEP solid at tolerance 1e−9. Its squared value is
4k² ∫(3x² + y² + z²) dV for the stated Lamé constants. The central inertia
tensor supplies all three moments independently of either mesh. This measures
discretization error on each polyhedral domain. The separate per-face
two-sided distance samples and volume checks quantify the geometry error.

The [snapshot](2026-12-01-elasticity.json) records per-face geometry checks,
Dirichlet node counts, oriented topology, signed volume, cell quality, CG
residuals and peak worker memory. Generation time for the fan comes from
the hash-matched replay, including its initial STEP inspection. Gmsh times
start at import into Gmsh after eligibility inspection. Assembly and solve
times exclude geometry verification. The [pilot](2026-12-01-elasticity-pilot.json)
retains two harness failures and two completed solves. Two subsequent startup
attempts failed before meshing, first on a metadata key and then on a progress
reporter argument. Only the final run supplies the comparison below.

From the repository root, with the Workbench progress module and repository on
PYTHONPATH, use the replay archive as the first positional argument.

```sh
qrun -l "Compare t20 Tet4 elasticity" --progress report --interrupt restart --check-start -- \
  env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  VTK_SMP_MAX_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python demos/solver/cad_t20.py \
  partition-meshes/t20_data-3.npz t20-elasticity.json
```

| Route | Divisions | Tet4 | Free DOFs | Energy error | Assembly (ms) | Solve (ms) |
|---|---:|---:|---:|---:|---:|---:|
| fan | 3 | 1,968 | 72 | 23.65% | 22.3 | 1.5 |
| gmsh-delaunay | 12 | 4,100 | 558 | 7.85% | 37.9 | 2.6 |
| gmsh-hxt | 12 | 3,818 | 453 | 8.45% | 32.1 | 2.5 |
| gmsh-delaunay | 24 | 26,810 | 7,665 | 4.01% | 208.1 | 21.3 |

The fan missed the 10% target. Both Gmsh algorithms reached it at 3.0792 mm requested size. The finer Delaunay setting used 1.5396 mm. Each row is a single Ryzen 7 7730U measurement. Other machines remain pending because the study host has no configured outbound route to them.

### Conforming refinement of the archived fan

Run the elasticity command above with `--refine-fan` and a separate output
file to reproduce the [refinement measurements](2026-12-01-refinement.json).
Each level starts from the hash-verified level-zero archive. The budget allows
two levels (125,952 cells) and 180 seconds per level, including the audit.
An initial invocation failed at argument parsing before meshing.

Meshers' seeded intersection adaptation requires implicit fields and constraint
masks. Its interior-node refinement retains the original boundary triangles.
This benchmark instead bisects every edge once, splits each tetrahedron into
eight along the shortest central octahedron diagonal, and gives each of the
four children of a boundary triangle its parent's STEP face label. The boundary
stays faceted. Subdivision adds displacement degrees of freedom along those
facets. Each level repeats the topology, signed-volume, cell-quality and
two-sided trimmed-face audits on its final coordinates.

The comparison uses the common 10% energy ceiling, the same CAD tolerances
and the STEP-derived reference norm of 5.7857522072. Stage totals include
the archived fan generation measurement, cumulative refinement from level
zero, assembly and solve. They exclude verification and archive I/O. The
Gmsh controls are the single runs from the preceding elasticity snapshot.

| Route | Tet4 | Free DOFs | Energy error | Sampled distance (mm) | Volume error | Generate / refine / assemble / solve (s) | Total (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Fan L0 | 1,968 | 72 | 23.65% | 0.03861 | 0.131% | 0.6015 / 0.0000 / 0.0223 / 0.0015 | 0.6254 |
| Fan L1 | 15,744 | 3,756 | 12.90% | 0.03861 | 0.131% | 0.6015 / 0.0427 / 0.1171 / 0.0167 | 0.7780 |
| Fan L2 | 125,952 | 45,576 | 6.48% | 0.03891 | 0.131% | 0.6015 / 0.3925 / 0.9082 / 0.4161 | 2.3184 |
| gmsh-delaunay, 12 divisions | 4,100 | 558 | 7.85% | 0.14138 | 0.519% | 0.1772 / 0.0000 / 0.0379 / 0.0026 | 0.2177 |
| gmsh-hxt, 12 divisions | 3,818 | 453 | 8.45% | 0.14138 | 0.519% | 0.1577 / 0.0000 / 0.0321 / 0.0025 | 0.1922 |
| gmsh-delaunay, 24 divisions | 26,810 | 7,665 | 4.01% | 0.04097 | 0.128% | 0.5058 / 0.0000 / 0.2081 / 0.0213 | 0.7352 |

Level two first meets the energy target. Both refinements passed all 21 face
audits and preserved the component volume. Denser sampling found a slightly
larger distance on the same facets. The level-two worker peaked at 1.30 GiB.
At the common energy ceiling HXT took 0.1922 s against 2.3184 s for the
refined fan. Even the finer Delaunay control, with comparable sampled CAD
distance and volume error, achieved lower energy error in 0.7352 s.
These timings cover one run per setting on the Ryzen 7 7730U. Other
configurations remain pending for the connectivity reason above.

### Refilling the tagged fan skin

Run the elasticity command with `--refill-fan` and a separate output file to
reproduce the [refill measurements](2026-12-01-refill.json). The input is the
same division-3 partition fan. The refill discards its interior tetrahedra.
At surface levels one and two, it bisects each distinct surface edge once
per level, including edges shared by STEP faces. Each of the four child
triangles inherits its parent's winding and face label.

External Gmsh 4.15.2 fills the closed discrete surface with Delaunay Tet4s.
The prescribed size is the STEP maximum extent divided by the listed
division count. Gmsh uses one thread, random seed 1 and its standard
tetrahedral optimizer. The harness restores the tagged triangles by exact
vertex coordinates and checks that they form the complete oriented boundary
of the returned tetrahedra. It repeats the same 21 trimmed-face audits and
elasticity solve as the fixed-boundary study.

Meshers' Rust vertex optimizer uses implicit geometry constraints. The
Schwarz workflow invokes the external MMG executable supplied by mmgpy.
The CAD benchmark environment had Gmsh available and no MMG executable on
its path. MMG quality in the table denotes the tetrahedron shape metric.
The remeshing time includes boundary subdivision, Gmsh and label recovery.

| Route and surface level, divisions | Tet4 | Free DOFs | Energy error | MMG quality min / p05 / median | Generate / remesh / assemble / solve (s) | Total (s) |
|---|---:|---:|---:|---:|---:|---:|
| fan-gmsh-refill L0, 12 | 2,302 | 174 | 20.62% | 0.00135 / 0.072 / 0.299 | 0.6015 / 0.0436 / 0.0242 / 0.0019 | 0.6713 |
| fan-gmsh-refill L0, 24 | 20,598 | 8,907 | 76.52% | 0.00004 / 0.114 / 0.669 | 0.6015 / 0.5157 / 0.1623 / 0.0242 | 1.3038 |
| fan-gmsh-refill L1, 12 | 10,293 | 1,038 | 12.55% | 0.00090 / 0.100 / 0.335 | 0.6015 / 0.2401 / 0.0774 / 0.0043 | 0.9234 |
| fan-gmsh-refill L1, 18 | 15,858 | 3,525 | 7.57% | 0.00149 / 0.134 / 0.467 | 0.6015 / 0.3241 / 0.1224 / 0.0094 | 1.0575 |
| fan-gmsh-refill L2, 18 | 51,994 | 8,601 | 5.45% | 0.00001 / 0.117 / 0.425 | 0.6015 / 1.5995 / 0.4223 / 0.0254 | 2.6487 |

Level one at 18 divisions used 92.3% fewer free DOFs than the passing red
refinement and reduced total time from 2.3184 s to 1.0575 s. The fifth
percentile of MMG quality rose from 0.034 to 0.134 while the minimum fell
from 0.00197 to 0.00149. The sampled boundary distance was 0.03861 mm and
the volume error was 0.131%. Direct HXT at 12 divisions still met the same
geometry and energy ceilings with 453 free DOFs in 0.1922 s.

The level-zero 24-division refill had a higher median quality than either
red refinement but missed the energy ceiling by 66.52 percentage points.
Three preliminary subdivided-skin attempts produced overlapping facets due
to a child-connectivity indexing error and were rejected before solving.
An earlier invocation failed at argument parsing. All tabulated refills use
the corrected implementation. Timings are single runs on the Ryzen 7 7730U.
Other machines remain pending because this host has no configured route to them.

### Native radial subdivision

The [Rust example](../../../crates/meshers-core/examples/cad_radial_fan.rs)
reads the archived fan, where the first vertex of each Tet4 identifies its
piece anchor. Each shell subdivision splits every triangle into four and
reuses each edge midpoint across both pieces and CAD tags. Each child
exterior triangle inherits its parent's winding and label. Inside each
piece the driver interpolates rings of points along the anchor-to-vertex
rays. Sorting the three outer vertex indices fixes each prism diagonal
consistently across adjacent prisms. The innermost triangle joins the anchor.

The [radial study](2026-12-01-radial.json) repeats the elasticity and pressure
controls above. Each row includes hash-matched archived STEP-to-fan time,
measured subdivision including the Rust JSON exchange, assembly and solve.
Geometry checks and archive reads are timed outside those stages. The t20
reference norm and Dirichlet conditions are identical to the red-refinement
study. Each row represents one run on the Ryzen 7 7730U. Other configurations
remain pending because this machine has no configured outbound route.

| t20 shell level | Inner radii (fraction of ray) | Tet4 | Free DOFs | Energy error | MMG min / p05 / median | Total (s) |
|---:|---|---:|---:|---:|---|---:|
| 0 | none | 1,968 | 72 | 23.65% | 0.00293 / 0.0371 / 0.145 | 0.625 |
| 0 | 0.32, 0.60, 0.82 | 19,680 | 9,360 | 19.14% | 0.00293 / 0.0252 / 0.178 | 0.818 |
| 1 | 0.50 | 31,488 | 12,612 | 13.89% | 0.00072 / 0.0122 / 0.083 | 0.953 |
| 1 | 0.32, 0.60, 0.82 | 78,720 | 36,516 | 11.26% | 0.00072 / 0.0218 / 0.141 | 1.598 |
| 2 | 0.38, 0.72 | 220,416 | 98,568 | 9.91% | 0.00018 / 0.0046 / 0.056 | 4.083 |

The [fine run](2026-12-01-radial-fine.json) meets the 10% energy target.
The archived level-two red refinement achieves 6.48% in 2.318 s with
45,576 free DOFs. Direct HXT achieves 8.45% in 0.192 s with 453 free DOFs.
Every radial t20 mesh retained all 21 face tags and their adjacencies, with
zero inconsistent interior faces. Signed volume error stayed at 0.131%.
Across these settings the maximum sampled CAD distance was 0.03891 mm.

On the division-four tube, adding three radial shells reduced the 1 MPa
bore-expansion error from 10.91% to 7.79%. Both exceed the 1% target.
All subdivided skins passed the analytic label check, with zero mislabelled
triangles, but the pressure solver rejected their wall vertices before
assembly. Subdividing a circular chord places its midpoint inside the
cylinder, outside the solver's 0.000001 mm vertex tolerance. These cases
have no measured pressure error.

Build the Rust example with `cargo build --locked --release --example cad_radial_fan`.
From the repository root, with the Workbench progress module and repository
on PYTHONPATH, run the following against the hash-verified replay meshes.
Add `--fine` and choose a different output file for the last row.

```sh
qrun -l "Compare native radial fans" --progress report --interrupt restart --check-start -- \
  env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  VTK_SMP_MAX_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python demos/solver/cad_radial.py \
  partition-meshes target/release/examples/cad_radial_fan radial.json
```

### Straight-sided Tet10 on the archived fan

Meshers assigns one shared midside node to each Tet4 edge. Placing it at the
chord midpoint preserves the faceted domain and gives each Tet10 an affine
coordinate map. All 1,528 coarse Tri6 faces and their 21 labels survived a
VTKHDF write/read check, including the midside IDs. The solver independently
reconstructed the exterior from the volume cells. The coarse fan therefore
inherits the archived 0.03861 mm sampled distance and 0.131% volume error.
The snapshot carries the parent distance for both levels. The separate Tet4
audit samples additional points on the subdivided skin, reaching 0.03891 mm.

The table uses the manufactured field, CAD reference norm and 10% ceiling
above. The exact displacement belongs to the quadratic space on each
straight-sided cell. Both Tet10 errors are at iterative solver precision,
so their ratio gives no estimate of a convergence rate for general loads.

| t20 route | Free DOFs | Relative energy error | Generation through solve (s) | Worker peak (MiB) |
|---|---:|---:|---:|---:|
| Fan Tet4, red level 1 | 3,756 | 0.1290 | 0.778 | 530 |
| Fan Tet10, coarse | 3,756 | 6.03e−10 | 0.745 | 450 |
| Fan Tet4, red level 2 | 45,576 | 0.0648 | 2.318 | 1,333 |
| Fan Tet10, red level 1 | 45,576 | 1.34e−9 | 2.294 | 608 |
| Gmsh HXT Tet4, 12 divisions | 453 | 0.0845 | 0.192 | 459 |

Direct HXT met the same energy and CAD ceilings in the least time. Its
maximum sampled CAD distance was 0.14138 mm. Fan timings combine the
hash-matched STEP generation time with measured refinement, elevation,
boundary setup, assembly and solve. Archive reads, reference integration and
export verification sit outside the timers. RSS is a process high-water mark;
the fan generation and geometry audit ran separately and peaked at 438 MiB on
t20. The [Tet10 snapshot](2026-12-01-fan-tet10.json) gives each stage,
Jacobian checks, residuals and tag counts. The [Tet4 refinement](2026-12-01-refinement.json)
and [Gmsh controls](2026-12-01-elasticity.json) ran previously on the same CPU.

On the independent four-division tube, the same manufactured field gave
5.24e−10 relative energy error. All 1,056 tagged Tri6 faces survived export.
The 1 MPa pressure check failed before assembly because the cylindrical
wall's chord midpoints exceed its CAD vertex tolerance. These single-thread
CPU measurements cover the Ryzen 7 7730U. Other configurations remain
pending because this host has no configured outbound route.

From the repository root, use the same environment and replay archives as
the radial study.

```sh
qrun -l "Verify Tet10 fan Tri6 export" --progress report --interrupt restart --check-start -- \
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python demos/solver/cad_fan_tet10.py partition-meshes fan-tet10.json
```

### Cubic elasticity on straight-sided tetrahedra

The solver prescribes $u=(s x^3,0,0)$ on every boundary node, including
midside nodes. Here $x$ is the first coordinate in mm relative to the OCC
centroid and $s=10^{-4}$ mm⁻². With $E=2.5$ MPa and $\nu=0.25$, both Lamé
constants are 1 MPa, the body force is $(-18s x,0,0)$ and the exact energy
density $\sigma:\epsilon$ is $27s^2 x^4$. Both element orders approximate
this field. Diagonally preconditioned CG uses relative tolerance
$10^{-10}$, absolute tolerance $10^{-12}$ and a 10,000-iteration cap.

The relative energy error integrates the strain difference over each
returned polyhedron. Its denominator uses that polyhedron's exact fourth
moment. On one tetrahedron the mean of $x^4$ is the sum of all 35
degree-four monomials in its four corner coordinates, divided by 35.
The driver checks this result against the 14-point degree-five Keast
rule to a relative tolerance of $2\times10^{-12}$. The same rule integrates
the squared strain error (degree four) and the Tet10 load (degree three).
The Tet4 load uses the four-point degree-two rule. Geometric error enters
the separate CAD acceptance checks.

Each worker starts from STEP. The fan uses the experimental partition
generator and native fan executable with three divisions on t20 and four
on the independent tube holdout. One red refinement splits each parent
into eight before edge elevation. Both Gmsh controls use direct Delaunay
with target size equal to the largest bounding-box extent divided by 12 or
24, seed 1 and one thread. Gmsh generates its own Tet10 with
`Mesh.SecondOrderLinear=1`. Every Tet10 midside coordinate must agree with
its chord midpoint to within $10^{-11}$ mm. The linear corner geometry
therefore suffices for the volume, orientation, quality and sampled
two-sided CAD checks. Each run also writes the solver skin to VTKHDF and
checks the connectivity and face labels on readback.

Acceptance requires the corpus topology and face checks, sampled CAD
distance at most 1% of the largest extent, volume error at most 1% and
relative energy error at most 10%. Each setting runs twice in fresh
workers. Total time starts at CAD inspection and ends after the energy
and moment checks. It includes mesh generation, refinement, geometry audit,
VTKHDF readback, assembly and solve. Worker startup, STEP lookup, digest
verification and result serialization sit outside the timer. Peak RSS is
the solver worker's own high-water mark. The fan executable runs in a
separate process.

Build the fan executable as above. With the solver dependencies and the
repository, solver demos, Python tests and Workbench progress module on
`PYTHONPATH`, run from the repository root.

```sh
qrun -l "Compare cubic elasticity on t20 and tube" --progress report --interrupt restart --check-start -- \
  env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  VTK_SMP_MAX_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python demos/solver/cad_cubic.py benchmarks/cad/partition/2026-12-01-cubic.json
```

| STEP | Route | Divisions | Red level | Cells | Free DOFs | Energy error | Total time, both runs (s) | Peak worker MiB¹ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| t20 | Fan Tet10 | 3 | 0 | 1,968 | 3,756 | 2.456% | 3.49, 3.52 | 488 |
| t20 | Fan Tet10 | 3 | 1 | 15,744 | 45,576 | 0.625% | 12.28, 12.22 | 645 |
| t20 | Gmsh Tet10 | 12 | 0 | 4,100 | 10,365 | 0.600% | 3.86, 3.82 | 504 |
| t20 | Gmsh Tet10 | 24 | 0 | 26,810 | 85,050 | 0.157% | 13.74, 13.64 | 790 |
| t20 | Gmsh Tet4 | 12 | 0 | 4,100 | 558 | 15.222% | 3.57, 3.61 | 489 |
| t20 | Gmsh Tet4 | 24 | 0 | 26,810 | 7,665 | 7.627% | 11.29, 11.26 | 659 |
| Tube | Fan Tet10 | 4 | 0 | 2,048 | 5,016 | 1.441% | 0.66, 0.66 | 482 |
| Tube | Fan Tet10 | 4 | 1 | 16,384 | 52,848 | 0.347% | 2.98, 2.92 | 645 |
| Tube | Gmsh Tet10 | 12 | 0 | 1,965 | 4,632 | 0.487% | 0.52, 0.52 | 490 |
| Tube | Gmsh Tet10 | 24 | 0 | 14,139 | 43,485 | 0.127% | 2.66, 2.63 | 639 |
| Tube | Gmsh Tet4 | 12 | 0 | 1,965 | 222 | 13.396% | 0.38, 0.37 | 470 |
| Tube | Gmsh Tet4 | 24 | 0 | 14,139 | 3,762 | 6.852% | 1.43, 1.48 | 562 |

¹ Larger of the two worker peaks.

The coarse fan had the shortest passing t20 total. At about 0.6% energy
error, direct Gmsh Tet10 took 3.82–3.86 s and the refined fan took
12.22–12.28 s. On the tube, the coarse Gmsh Tet10 had the shortest
passing total. Coarse Gmsh Tet4 passed the geometry checks on both
solids and missed the field ceiling in all four attempts. The other
20 runs passed both gates. All 21 t20 face labels and all four tube
labels survived readback. The comparison covers one Ryzen 7 7730U.
Other machines remain pending because this host has no configured outbound route.

The [raw runs](2026-12-01-cubic.json) include per-face distances,
element quality, stage times, worker memory and both normalizations.

### Cost of the trimmed-face audit

On the coarse t20 fan, the forward distance loop took 2.477 s of a 2.687 s
geometry audit. Each sample constructed an OCC distance solver with the same
trimmed face. Loading the face once per tag lets OCC reuse its preparation
while evaluating every vertex, edge midpoint and triangle centroid.

| Cubic Tet10 mesh | Median audit, readback and setup before (s) | After (s) |
| --- | ---: | ---: |
| t20 fan, 3 divisions | 2.738 | 2.580 |
| t20 fan, one red refinement | 9.864 | 9.380 |
| t20 Gmsh, 12 divisions | 3.176 | 3.042 |
| Tube Gmsh, 12 divisions | 0.288 | 0.258 |

Five pairs per mesh ran in fresh processes on the Ryzen 7 7730U, alternating
which version ran first. Each worker compared its coordinates, corner cells,
skin and tags with the saved baseline arrays before timing the geometry audit.
The setup column includes that comparison and the VTKHDF skin readback.
Generation, assembly and solve have separate timers. All 40 runs reproduced
the baseline geometry records, verified face counts and solver values exactly.
The [measurements and configuration](2026-12-01-audit.json) identify the
four settings for the cubic driver above. Other machines remain unmeasured.

### Cubic elasticity after IGES exchange

Both IGES fixtures come from the pinned Gmsh tutorial t20 STEP solid. OCCT
7.9 wrote the imported solid with `IGESControl_Writer("MM", mode)`,
`AddShape(solid)` and `Write`. Mode 0 writes the 21 trimmed faces in
`t20.iges`. Mode 1 also carries the solid topology in `t20-solid.iges`.
Replay the cubic command above with `--iges` and a new output filename.

Each imported face had exactly one STEP match within 0.0001 mm in centroid
and 0.001 mm² in area. Both mappings preserved the original numbering. The
largest centroid difference was 3.37e-9 mm and the largest area difference
was 3.93e-7 mm². The mode 1 solid had one closed shell and a signed volume
of 18,384.504518 mm³, versus 18,384.504524 mm³ in STEP. The driver audits
each mesh against the original trimmed STEP faces in both directions and
checks the remapped labels after VTKHDF readback.

At 0.00001 mm tolerance, OCCT sewing took 0.030 s on the mode 0 export
and left four free edges. Gmsh healing and face-centroid extraction took 0.040 s,
returned zero solids and left three of 21 faces without a centroid match
at that tolerance. All 12 face-set attempts failed before assembly.
The [sewing measurements](2026-12-01-iges-sewing.json) include the
candidate original labels for every repaired face.

The solid-form IGES runs used the STEP study's 10% relative energy,
1% relative volume and 0.370 mm sampled two-sided boundary limits. Times
below are medians of two fresh workers on the Ryzen 7 7730U. Generation
includes remapping. Total also includes reference inspection, face matching
and post-solve integration.

| Route | Divisions / red level | Energy error | Max distance (mm) | Volume error | Generate (s) | Audit and setup (s) | Assemble (s) | Solve (s) | Total (s) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| fan10 | 3 / 0 | 2.456% | 0.0386 | 0.131% | 0.498 | 2.590 | 0.105 | 0.020 | 3.513 |
| fan10 | 3 / 1 | 0.624% | 0.0386 | 0.131% | 0.609 | 9.376 | 0.748 | 0.840 | 12.002 |
| gmsh10 | 12 / 0 | 0.588% | 0.1414 | 0.519% | 0.196 | 3.034 | 0.228 | 0.055 | 3.817 |
| gmsh10 | 24 / 0 | 0.157% | 0.0410 | 0.128% | 0.630 | 9.890 | 1.391 | 0.860 | 13.265 |
| gmsh4 | 12 / 0 | 15.097% | 0.1414 | 0.519% | 0.165 | 2.982 | 0.037 | 0.003 | 3.479 |
| gmsh4 | 24 / 0 | 7.543% | 0.0410 | 0.128% | 0.519 | 9.715 | 0.209 | 0.021 | 10.870 |

At roughly 0.6% energy error, direct Tet10 finished sooner while the
refined fan followed the trimmed faces more closely. At the common 10%
energy ceiling, the coarse fan had the shortest passing total among the
tested settings. Direct Tet4 needed 24 divisions to pass. Other machines
remain pending because this host has no configured outbound route.
[Raw runs and configuration](2026-12-01-iges-cubic.json)

### Recovering the face-set trims

The four free edges are two pairs at y = 188.5 mm, around the 11 mm
radius opening. In one-based OCCT face/edge order the pairs are 1/7
with 19/4 and 1/8 with 20/4. The independent STEP file shares a quadratic
B-spline semicircle at each junction, with cubic pcurves on face 1 and
linear pcurves on faces 19 and 20. All four uses span −34.5575191895 to 0.

The default IGES read builds degree-14 space curves on face 1. Across 257
uniform parameter samples per edge, their maximum radial error is
0.000368 mm. Lifting the corresponding IGES pcurve onto the surface
differs from that space curve by up to 0.00000456 mm. Faces 19 and 20
keep degree-2 curves with radial error below 0.0000000005 mm.
Sewing only these three faces at 0.00015 mm still leaves all four edges
free after the final 0.00001 mm sew. At 0.0002 mm the shell closes.
Gmsh passes on that solid, but the three-division fan loses source face
14 during partition. [Tolerance-only runs](2026-12-01-targeted-sew.json)

A second read with OCCT IGES surface-curve mode 3 supplies face 1 from
the file's model-space representation. Keeping the default read for the
other 20 faces closes the shell at 0.00001 mm. After solid-form IGES
export and reimport the BRep is valid, with signed volume 18,384.493150
mm³. Each recovered face matches one original IGES face and one STEP
label under the existing area and centroid limits. The recovered solid
supplies the mesh geometry. STEP supplies the independent reference.

| Tet10 route | Divisions | Energy error | Sampled two-sided distance (mm) | Mesh volume error |
|---|---:|---:|---:|---:|
| Fan | 3 | 2.480% | 0.04069 | 0.1323% |
| Gmsh | 12 | 0.586% | 0.14099 | 0.5139% |

Both repeats passed the existing cubic elasticity and VTKHDF skin
connectivity and label checks. The four-division fan crossed a partition
bound by 0.00000602 mm. At five divisions two solids occupied the same
grid cell. The [raw runs](2026-12-01-trim-recovery.json) retain both
rejections. Only the local Ryzen configuration was measured.

Generate the recovered input with
`python tools/cad_t20_sew.py recovered.iges`. Run the cubic driver
above with `--recovered recovered.iges` and a fresh output filename.
Add `--tolerance-only` to the recovery command to replay the first trial.
Cubic worker timings exclude the separate recovery command.

### Automatic trim selection experiment

Run `python tools/cad_iges_trim.py input.iges recovered.iges` for a single
closed shell or a face set. After sewing at 0.00001 mm, the tool tries one
model-space replacement at a time on the faces that own free edges. It
requires a unique closed, valid solution and matches donor and exported faces
by centroid (0.0001 mm) and area (0.001 mm²). The JSON output maps each
exported face label to its source label. Symmetric or ambiguous matches
can reject a repair.

`python tools/check_iges_trim.py results.json` replays the original group,
its reversed IGES member list, the independent box, and the box with its
outer face displaced by 0.01 mm. The affected t20 face moved from label 1
to 21. Both recovered solids retained all 21 source labels. The box retained
its six labels and volume of 384 mm³. Its displaced face left eight free
edges and the tool rejected it. Trim distances use 33 samples per source
edge in each direction. Recovery timings include import, selection, trim
measurement, export and reimport. [Recovery trials](2026-12-01-auto-trim.json)

The local Ryzen cubic replay passed both repeats at three fan divisions
and twelve Gmsh divisions, with energy errors of 2.480% and 0.586%.
The four- and five-division fan cases retained the same partition failures.
Other configurations remain unmeasured. [Solver trials](2026-12-01-auto-trim-solver.json)

### Aligning the experimental fan cuts to recovered trims

At commit `e18cb382`, the four-division grid placed its middle z cut at
−0.0000060182 mm. Piece 12 of 64 included the trimmed vertex
(18.475208614, 160.495226588, 0) mm, to the digits shown. Direct BRep
vertex inspection and the independent STEP vertex agree there within
0.000000001 mm. The split shell itself therefore crossed the requested
plane. The offset originated in the midpoint of the asymmetric OCC bounds.
[Baseline replay](2026-12-01-trim-grid.json)

The experimental splitter moves an interior plane to the nearest source
vertex coordinate when the plane lies within that vertex's OCC tolerance
and all candidate coordinates agree within 0.000001 mm. The cell check
uses the resulting planes. A deliberate 0.000006 mm shell crossing still
rejected. At five divisions both repeats still rejected two solids in one
cell.

Both four-division repeats retained all 21 source labels through VTKHDF,
with one component, zero nonpositive tetrahedra and zero nonmanifold
tetrahedral faces. The mesh had 2,634 tetrahedra, 5,781 free DOFs and
signed volume 18,407.554 mm³ (0.1254% error). The sampled two-sided
distance was 0.03782 mm. For the cubic problem above, Tet10 energy
errors were 1.845% for the fan and 0.586% for Gmsh at twelve divisions.
Replay the recovered-input cubic command above on the new revision.
[Aligned-grid runs](2026-12-01-aligned-grid.json)

The independent tube passed the same geometry and solver checks with
1.441% energy error for the four-division fan and 0.487% for Gmsh at
twelve divisions. These runs used the local Ryzen configuration.
Other configurations remain pending. [Tube runs](2026-12-01-grid-holdout.json)

### Disconnected pieces in five-division fan cells

In both t20 imports, ten grid cells each contained two trimmed solids.
The minimum OCC solid-to-solid distance was 1.898137 mm. The fan keeps
one anchor per solid. It accepts a pair in the same cell only when OCC
reports positive clearance without containment and the axis-aligned
boxes enclosing the two fans have a separating gap. Both gaps must
exceed 0.000001 mm. Each box includes the anchor and every shell vertex,
so it encloses every tetrahedron in that fan.

An independent slotted block has a 2 mm gap in fifteen cells. The test
recovered all fifteen pairs and the analytic volume of 940 mm³. A shell
vertex 0.000006 mm outside its grid cell still rejected. On the tube,
two pieces in cell (3, 2, 3) touched at five divisions. Both repeats
rejected with zero CAD and fan-box clearance.

The table reports the first of two runs at each prescribed resolution
for the cubic elasticity problem above. All completed meshes passed
the face-incidence, shared midside node, geometry and VTKHDF skin
connectivity and label checks. Both t20 imports retained 21 labels.
Distances are the maximum of the two sampled directions.

| Input | Tet10 route | Divisions | Free DOFs | Energy error | Distance (mm) | Total (s) |
|---|---|---:|---:|---:|---:|---:|
| t20 STEP | Fan | 5 | 9,393 | 1.295% | 0.04223 | 5.15 |
| t20 STEP | Gmsh | 12 | 10,365 | 0.600% | 0.14138 | 3.70 |
| Recovered IGES | Fan | 5 | 9,408 | 1.284% | 0.04231 | 5.42 |
| Recovered IGES | Gmsh | 12 | 10,260 | 0.586% | 0.14099 | 3.93 |
| Tube STEP | Fan | 5 | — | Rejected | — | — |
| Tube STEP | Fan | 4 | 5,016 | 1.441% | 0.00804 | 0.65 |
| Tube STEP | Gmsh | 12 | 4,632 | 0.487% | 0.04050 | 0.52 |

To replay, use the queued cubic driver above with `--cell-pieces --recovered
recovered.iges` and a fresh output filename. The recovered input came from
the automatic trim selection experiment. The local Ryzen runs include
generation, assembly and solve times, worker peak memory, per-pair
clearances and failed-attempt elapsed times. Other configurations remain
unmeasured. [Raw runs](2026-12-01-cell-pieces.json)

### Cost of the five-division t20 fan

On the Ryzen 7 7730U, import and splitting took 0.77–0.80 s, shell
tessellation 0.10 s, and visibility anchor construction (one LP per
piece) 0.16–0.17 s. These are two-run means for the two t20 imports.
A box-center candidate certified against every shell facet and the
narrowest box span avoided 15 of 130 LPs per import. It saved about
0.01 s in generation. End-to-end time increased slightly in both
comparisons. The four-division tube benefited more, with 32 of 64 LPs
avoided. Commit `67db0c9a` preserves this experiment for replay.

The retained change checks tolerance-expanded OCC geometry bounds on
pieces sharing a grid cell. A separating axis certifies a lower bound
on solid clearance. Overlapping or insufficiently separated boxes
still require the OCC distance and containment check. Both paths also
require separation of the boxes enclosing the fan tetrahedra.

| Input | Baseline fan generation (s) | Revised fan (s) | Gmsh (s) | Baseline fan total (s) | Revised fan total (s) | Gmsh total (s) |
|---|---:|---:|---:|---:|---:|---:|
| t20 STEP | 1.531 | 1.158 | 0.205 | 5.142 | 4.771 | 3.716 |
| Recovered IGES | 1.530 | 1.092 | 0.190 | 5.355 | 5.012 | 3.886 |
| Tube STEP, four fan divisions | 0.217 | 0.218 | 0.064 | 0.620 | 0.645 | 0.482 |

Times are means of two runs at prescribed resolution. Both t20 inputs
certified all ten pairs by bounds. Every completed fan retained its
baseline geometry audit, verified label counts, minimum and fifth-percentile
MMG quality, solver residual and energy error. The t20 fifth percentile
was 0.0239 for the fan and 0.388–0.393 for Gmsh. Gmsh's cubic energy
error was 0.586–0.600%, compared with 1.284–1.295% for the fan. The
five-division tube still rejected on zero clearance in both repeats.
Other machines remain unmeasured.

Replay the cell-pieces driver above at the corresponding commit. The
reports include input and binary hashes, settings, per-run timings and
failed attempts. [LP baseline](2026-12-01-anchor-baseline.json) ·
[Box-center experiment](2026-12-01-anchor-candidate.json) ·
[CAD bounds](2026-12-01-anchor-bounds.json)

### What limits quality in the fan's lowest five percent?

On the fixed five-division t20 mesh, the height factor was the smallest
of the three MMG factors in 134 of 188 lower-tail STEP tetrahedra and
136 of 189 recovered IGES tetrahedra. Median height factors were 0.107
and 0.111, compared with 0.246 for shell shape and about 0.575 for
lateral offset. The independent four-division tube had a different
limitation. Shell triangle shape was the smallest factor in all 104 tail
cells. These counts describe the returned cells. They do not predict
how far a shared anchor can move inside a piece.

The centroid trial moved the anchor to the mean of the shell vertices
in 58 of 130 pieces on each t20 import. This raised mesh p05 by 9.2%
but increased the cubic Tet10 relative energy error on both imports.
On the tube it moved 19 of 64 anchors and improved both measures.

To test the height finding, the second trial moved each anchor inward
along its lowest-quality facet's normal by half the original minimum
shell altitude. Both trials required positive clearance above the seam
tolerance on every facet, a piece minimum quality at least as high as
before, and a higher piece p05. The normal move passed on 64 STEP
pieces, 65 IGES pieces and one tube piece.

| Input | MMG p05, reference / centroid / normal | Energy error (%), reference / centroid / normal | Generation (s), reference / normal | Total (s), reference / normal |
|---|---|---|---|---|
| t20 STEP | 0.02390 / 0.02609 / 0.02538 | 1.2955 / 1.3101 / 1.2947 | 1.127 / 1.165 | 4.757 / 4.762 |
| Recovered IGES | 0.02391 / 0.02609 / 0.02535 | 1.2844 / 1.2989 / 1.2857 | 1.106 / 1.156 | 4.957 / 5.035 |
| Tube STEP, four divisions | 0.16420 / 0.17027 / 0.16420 | 1.4409 / 1.3797 / 1.4409 | 0.231 / 0.248 | 0.636 / 0.653 |

Times are means of two runs on the Ryzen 7 7730U. The normal move
preserved each mesh's minimum quality, incidence checks, per-face
sampled distances, solver-read label counts and free DOFs. Relative
solver residuals stayed below 1e-10. Both five-division tube repeats
again failed the disjoint-piece check with zero CAD and fan-box gaps.

Keep the reference anchor as the default. The normal move cost generation
time on every completed case and gave opposite energy-error changes on
the two t20 imports. The four-division tube gives a reason to investigate
shell triangle shape separately. Other configurations remain unmeasured.

Replay the cell-pieces command with the recovered input and
`--normal-trial` at commit `7cb5c0ab`. The report retains assembly and
solve times, worker peak memory, component volumes and failed rows.
[Baseline](2026-12-01-quality-baseline.json) ·
[Reference and Gmsh](2026-12-01-quality-reference.json) ·
[Centroid trial](2026-12-01-quality-centroid.json) ·
[Facet normal trial](2026-12-01-quality-normal.json)

### Can an interface diagonal flip improve the tube's shell triangles?

Of the 104 four-division tube cells at or below MMG p05, 26 had a tagged
exterior triangle. The other 78 had an interior diagonal on a planar
partition face that could be flipped within a convex quadrilateral.
In every case the alternative failed to improve the worse triangle's
area-to-squared-edge-length ratio. Counts are by tetrahedron. Two cells
can share the same interface triangle.

The opt-in `--flip-trial` visits each untagged planar CAD face once,
before either incident piece uses it. It tries disjoint interior-edge
flips and retains a flip only if the smaller of the two ratios increases
by more than 1e-12. The reference anchor and visibility checks run on the
resulting shells. No flip passed anywhere in the three completed meshes.

| Input | MMG p05 | Tet10 energy error | Generation seconds, baseline / trial | Total seconds, baseline / trial |
|---|---:|---:|---:|---:|
| t20 STEP | 0.02390 | 1.2955% | 1.127 / 1.196 | 4.757 / 4.799 |
| Recovered IGES | 0.02391 | 1.2844% | 1.106 / 1.152 | 4.957 / 5.060 |
| Tube STEP, four divisions | 0.16420 | 1.4409% | 0.231 / 0.252 | 0.636 / 0.658 |

Times average two runs on the Ryzen 7 7730U. Each completed run matched
the baseline MMG distribution, energy error, component volumes, sampled
two-sided boundary distances, incidence checks and solver-read face counts.
Both five-division tube attempts failed the same zero-clearance check.
Other configurations remain unmeasured.

Replay the cell-pieces driver with the recovered input and `--flip-trial`.
[Baseline](2026-12-01-quality-reference.json) · [Flip trial](2026-12-01-quality-flips.json)

### Moving cutting planes away from trimmed edge extrema

The experimental `--shift-trial` uses vertex coordinates and the axis
bounds of each trimmed CAD edge. Vertex snapping runs first. A remaining
interior plane within one eighth of a grid spacing of a projected feature
may move by that amount if the shift increases its nearest clearance and
crosses no projected feature. Planes within the seam tolerance stay fixed.
The rule uses only the imported geometry.

Each entry gives reference / trial values at fixed partition count.
Total time averages two runs on the Ryzen 7 7730U.

| Input | MMG minimum | MMG p05 | Free DOFs | Cubic energy error | Total seconds |
|---|---:|---:|---:|---:|---:|
| t20 STEP, 5 | .001238 / .000178 | .02390 / .04525 | 9393 / 8253 | 1.295 / 1.488% | 4.757 / 4.550 |
| Recovered IGES, 5 | .001238 / .000178 | .02391 / .04526 | 9408 / 8280 | 1.284 / 1.491% | 4.957 / 4.853 |
| Tube STEP, 4 | .13011 / .13011 | .16420 / .16420 | 5016 / 5016 | 1.441 / 1.441% | .636 / .629 |

Four planes moved on each t20 import. Both passed topology and solver
readback checks. The sampled two-sided boundary maximum rose from 0.0422
and 0.0423 mm to 0.0438 mm. Relative volume errors rose from 0.101% and
0.104% to 0.119% and 0.121%. The four-division tube kept its grid.
Both five-division tube repeats failed the disjoint-piece check with zero
clearance. Keep the reference grid as default. The shift improved p05 on
t20 but degraded the worst element and increased error. The tube results
give no evidence of improved shell triangles. Other machines remain unmeasured.

Replay the cell-pieces driver with the recovered input and `--shift-trial`.
[Reference](2026-12-01-quality-reference.json) · [Shift trial](2026-12-01-grid-shift.json)

### Which plane moves produce the t20 minimum?

All 16 subsets of the four proposed moves ran on the same STEP input at five
divisions. The limiting pair moves the outer positive x plane from 11.0851 to
12.0089 mm and the outer positive z plane from 9.6001 to 8.8001 mm. Moving
only x gives a minimum of .00027093, moving only z gives .00050258, and
moving both gives .00017794. The pair reproduces the full trial's worst
triangle and anchor exactly. Removing either positive plane from the full
trial still leaves a minimum below .000178 because another corner then
limits the mesh. The two z moves alone yield the highest p05 (.05108) and
the lowest energy error (1.239%) of the 16 settings, at a minimum of .000503.
Every nonempty subset lowers the minimum from .001238.

The limiting tetrahedra in both grids occupy cell (4,4,4), indexed from zero.
Their base lies on the upper interior z cut, with one edge along y=188.5 mm.
Coordinates and lengths below are in mm. Piece and partition-face IDs start
at one, Tet4 indices at zero. Both faces are internal (CAD boundary tag 0).

| Grid | Tet4 / piece / face | Three base edges | Anchor (x,y,z) | Normal height |
|---|---|---|---|---:|
| Reference | 1812 / 64 / 221 | .14617, 1.84850, 1.71483 | 11.76135, 182.64978, 10.27629 | .67623 |
| All four moves | 1748 / 56 / 199 | .03539, 1.38569, 1.35371 | 12.51605, 182.48073, 9.30723 | .50717 |

The base shape factor falls from .05717 to .01916, and the lateral anchor
offset factor from .02597 to .01129. The height factor changes only from
.83377 to .82271. The recorded base vertices allow direct reconstruction.

The experimental rejection rule builds both fans when a plane can move and
accepts the shifted mesh only if both its Tet4 minimum and p05 equal or
exceed the reference values. It scores final coordinates before elevation
and solves once. Single-run totals below include generation, diagnostics,
readback, assembly and solve. Candidate seconds include generating the
alternative and scoring both fans. Each slash lists reference / shifted /
guarded in order.

| Input | Free DOFs | Cubic energy error (%) | Sampled two-sided max (mm) | Relative volume error (%) | Total (s) | Candidate (s) |
|---|---|---|---|---|---|---:|
| t20 STEP | 9393 / 8253 / 9393 | 1.295 / 1.488 / 1.295 | .04223 / .04379 / .04223 | .101 / .119 / .101 | 4.71 / 4.55 / 5.87 | 1.05 |
| Recovered IGES | 9408 / 8280 / 9408 | 1.284 / 1.491 / 1.284 | .04231 / .04379 / .04231 | .104 / .121 / .104 | 4.99 / 4.89 / 6.01 | 1.04 |
| Tube STEP, four divisions | 5016 each | 1.441 each | .00804 each | .0935 each | .59 / .61 / .63 | 0 |

The recovered import repeats the t20 minimum and p05 to four significant
figures for the minima and within .000002 for the shifted p05. It tests a
separate import of the same physical part. The four-division tube has no
proposed move and keeps minimum .13011 and p05 .16420. All three five-division
tube runs failed the zero-clearance check in cell (3,2,3). The guard recovered
the reference accuracy at extra cost on both imports. Keep vertex snapping
as the default. Timings cover one Ryzen 7 7730U configuration. Other machines
remain unmeasured.

Run the plane ablation driver with the recovered IGES and an output JSON
as positional arguments in the cell-pieces benchmark environment. Repeat
with `--guard` for the timed rejection test.

[Driver](../../../demos/solver/cad_plane_ablation.py) ·
[All subsets and controls](2026-12-01-ablation.json) ·
[Timed guard](2026-12-01-ablation-guard.json)

### Can short cut edges predict a harmful plane move?

On the Ryzen 7 7730U, the exact split-edge test detected all 15 t20 moves
that lowered minimum fan quality, but it would also have rejected all three
moves that improved cubic energy error. The two objectives give different
answers on the same physical part.

The experimental rule flags a candidate when either the shortest edge or
the fifth percentile of edge lengths drops relative to mask 0 (relative
comparison tolerance 1e-8). It measures each distinct positive-length
OCC edge incident to an internal cut face once, including its trimmed
boundary. The measurements precede tessellation. Fan quality uses the
minimum and fifth percentile on the final coordinates, as in the guard above.

| t20 STEP outcome, masks 1 through 15 against mask 0 | True positives | False positives | True negatives | False negatives |
|---|---:|---:|---:|---:|
| Either fan quality statistic decreases | 15 | 0 | 0 | 0 |
| Cubic relative energy error increases | 12 | 3 | 0 | 0 |

Shortest edge alone misses masks 1, 4 and 5 for fan quality. Including the
fifth percentile catches them. Masks 2, 8 and 10 shorten the minimum edge
but improve energy error. The recovered IGES all-moves comparison is a true
positive for both outcomes. It repeats the same physical geometry.

On the independent tilted tube, the rule allowed a move that recovered an
empty visibility kernel at four divisions and flagged a move that lost the
kernel at five. The four-division tube and both slot grids produced the same
fans with zero proposed moves. The five-division slot retained 15 certified
cooccupied pairs. Counting recovered or equal valid fans as negatives and
new failures as positives gives one true positive, four true negatives and
zero false positives or negatives on those five independent comparisons.
Three of the negatives exercise the no-move path.

Five other independent comparisons failed on both grids and have no ranked
quality outcome. Both notch grids failed the visibility test, the five-division
tube failed ownership at zero CAD and fan clearance, and both box grids
rejected a shell extending 0.000006 mm beyond its assigned cell. For the box
we deliberately offset the first physical x cut while retaining the original
ownership grid. The edge rule flagged none of the five. It cannot certify
ownership or validity.

For t20 mask 15, measuring both grids took 1.86 s on STEP and 1.76 s on
recovered IGES. These single-run sums include two imports, plane selection,
OCC splits, edge traversal and statistics. The input bounding box was
already available. Reusing the baseline measurement would leave 0.916 s
and 0.832 s respectively for the candidate, compared with 1.05 s and
1.04 s to generate and score the alternative fan in the earlier guard.
The modest saving and the three false energy rejections do not justify
adding this rule to generation. Other hosts remain unmeasured.

Replay the cut-edge driver with the recovered IGES and output JSON as its
two positional arguments in the same queued environment as the plane
ablation. A mask of -1 enables every proposed move.

[Cut-edge driver](../../../demos/solver/cad_cut_edges.py) ·
[All 38 measurements and configuration](2026-12-01-cut-edges.json)

### Does a geometry-derived frame make tube partitions repeat across rotations?

The four-division frame produced accepted fans on the offset-seam tube in
both placements and both exchange formats. The Cartesian grid passed in the
straight placement and lost the visibility kernel when tilted. At five
divisions the tilted Cartesian grid passed, but straight Cartesian and both
frame placements failed to certify disjoint pieces. Keep the frame experimental.

Each straight-placement control rigidly moves the *same imported solid* before
meshing. The driver brings the nodes back before measuring against the original
CAD faces and applying the cubic field. The independent straight tube with
aligned seams exercises a different topology. The original tilted input's
maximum extent sets the deflection and Gmsh size for both placements.

The frame groups principal moments within a relative gap of 1e-7 of the
largest moment. It resolves the smallest-dimensional eigenspace first and
projects ordered CAD vertex offsets into each space to choose the axes.
A cross product completes the right-handed basis. An earlier rule tried
to resolve the entire repeated radial eigenspace first. The aligned tube's
seam vertices span only one radial direction, so all four of its frame runs
failed. The regression test rotates boxes with equal transverse dimensions
and differences of 1e-8 and 1e-4 mm. The axes tracked the rotation in each
test. The choice depends on imported topology order.

Single-run results below use the tilted STEP input, affine Tet10 cells,
E = 2.5 and Poisson ratio 0.25. The solver prescribes the centered cubic
x-displacement on the full boundary, integrates its body force and measures
relative energy error against that field on the mesh domain. The target is
10%. These are fixed generation settings, with different cell counts.

| Route and divisions | Tets | Free DOFs | MMG min / p05 | Bore radius (mm) | Energy error | Generate / assemble / solve (s) | Total (s) | Peak worker MiB |
|---|---:|---:|---|---:|---:|---|---:|---:|
| Frame 4 | 1,904 | 4,719 | .0564 / .1671 | 2.9920 | 1.396% | .220 / .105 / .023 | .600 | 480 |
| Cartesian 5 | 3,880 | 9,510 | .0000382 / .00585 | 2.9815 | 1.393% | .447 / .225 / .191 | 1.317 | 499 |
| Gmsh 12 | 1,740 | 4,131 | .2590 / .5264 | 2.9625 | .540% | .058 / .099 / .016 | .453 | 485 |

The four-cut STEP frame kept 1,904 tets and MMG p05 of .1671 in the straight
control. The energy error there was 1.390%. The two meshes differed slightly
despite equivalent partition axes. In both formats, accepted tubes passed
the face adjacency and exported Tri6 tag checks. Boundary edges covered the
full 4 mm of each cylindrical seam. Triangle-to-axis clearance uses the full
triangles, while two-sided CAD distance uses samples. On tilted STEP, the
frame's sampled maximum distance was .0107 mm and volume error was .261%.
Every returned Tet10 passed the midpoint check and had positive corner
orientation. The fan also checks each piece's shell winding, visibility and
cell ownership before returning tetrahedra.

On the independent notch, both fan grids failed visibility at both counts.
Gmsh passed with .426% energy error. The aligned-seam tube passed both
four-cut grids and failed both five-cut grids in STEP and IGES. Only the
Ryzen 7 7730U configuration was measured. Other hosts remain pending.

Replay the cubic driver with its output path and `--frame-study` in the
queued environment used for the other cubic runs. Each record includes the
route, divisions, status and either measurements or the rejection reason.

[Initial frame and failures](2026-12-01-frame.json) ·
[Revised frame, placement controls and holdout](2026-12-01-frame-final.json)

## Local split at the semicircular notch

The first rejected piece in each Cartesian grid has an empty kernel in the
trimmed solid. A visible point must lie in the piece's CAD bounding box and
on the material side of the tangent plane at each end of its cylindrical
trim. Maximizing the common signed clearance against just those eight planes
gives an upper bound on the CAD kernel altitude. The bounds and the split
outcomes agreed on STEP and IGES.

| Divisions | Piece | CAD upper bound (mm) | Shell altitude (mm) | Child shell altitudes after radial bisection (mm) | Shared faces changed |
|---|---|---:|---:|---|---:|
| 4 | 6 of 64 | −0.4184 | −0.2876 | 0.1524, 0.3187 | 2 of 4 |
| 5 | 4 of 125 | −0.3978 | −0.2967 | 0.1068, −0.0313 | 2 of 4 |

OCC split only the failing piece along the plane through the cylinder axis
and the midpoint of the trimmed arc. Both trials subdivided interfaces owned
by untouched neighbors. The experiment rejected both before assembly. The
full result records the split cost and the time to rejection.

The cubic displacement study above uses affine Tet10 cells. For the prism
comparison, the public prism generator supplied the linear tetrahedra and
the study added midpoint nodes. Both comparators used 1 mm target size.
At this fixed setting the prism used 13,839 free DOFs for 0.243% energy
error and Gmsh used 5,529 for 0.426%, in both formats. On STEP, sampled
two-sided boundary distances were 0.0128 and 0.1011 mm respectively.
STEP total times were 0.864 and 0.578 s. Direct IGES total times were
0.812 and 0.568 s. Sewing and relabeling IGES cost Gmsh another 0.0046 s
within its 0.592 s total. The four-division tube and five-division t20 STEP
fan controls passed at 1.441% and 1.295% energy error.

Replay the cubic driver with an output path and `--notch-study`. Timings
are single runs on the Ryzen 7 7730U. Other configurations remain pending.
[Measurements and rejected trials](2026-12-01-notch-local.json)

## Conforming radial cuts at the semicircular notch

The experimental cubic driver first partitions the imported solid on the
Cartesian grid to find the trimmed cylindrical arcs. It then splits the
original solid with all grid planes and the distinct radial bisectors in one
OCC operation. Each interface has one triangulation shared by both owners.
The reported times include both splits, mesh verification and the solve.

On both STEP and IGES, two radial planes gave all 88 four-division pieces
a positive kernel on the tessellated shell (minimum altitude 0.0830 mm).
All 202 interior faces had two owners. The Tet10 exterior matched the
labeled skin, including face adjacencies. The sampled two-sided boundary
distance was 0.00506 mm and relative volume error was 0.0159%.
At five divisions, all 444 shared faces had two owners, but five of the
180 pieces failed visibility at −0.0313 mm. The driver rejected both meshes
before assembly and recorded the individual failures.

| Notch route | Free DOFs | Cubic energy error | STEP total (s) | IGES total (s) |
|---|---:|---:|---:|---:|
| Four-division radial fan | 4,155 | 3.162% | 0.636 | 0.659 |
| Public prism, 1 mm, elevated to Tet10 | 13,839 | 0.243% | 0.830 | 0.821 |
| Gmsh Tet10, 1 mm | 5,529 | 0.426% | 0.581 | 0.607 |

Gmsh with IGES sewing and relabeling took 0.602 s. These single runs use
fixed settings with different achieved errors. On the independent tube,
ten radial planes increased the four-division partition from 64 to 160 pieces.
Energy error fell from 1.441% to 1.332% and total time rose from 0.638 to
1.540 s. Only the Ryzen 7 7730U configuration has measurements.

Replay the cubic driver with an output path and `--radial-study`.
[Measurements and rejection details](2026-12-01-notch-radial.json)

## Bisection of the rejected notch trims

On both notch imports, the five rejected pieces in the 180-piece radial
partition had the same best tessellated-shell altitude, −0.03126 mm.
Their cylindrical trim midpoints selected one distinct additional plane.
Splitting the original solid with all three radial planes and the grid
produced 205 visible pieces with a minimum kernel altitude of 0.04106 mm.
All 509 internal CAD faces had two owners. The exterior retained all eight
labels and all 18 label adjacencies through the quadratic skin check and
VTK boundary-tag readback. The sampled two-sided distance was 0.00529 mm
and relative volume error was 0.0146%. All tetrahedra had positive volume.
MMG quality was 0.00259 at the minimum and 0.0456 at the fifth percentile.

Starting from the Cartesian grid instead took two rounds of one plane each.
Five pieces failed at each of the first two partitions (125 and 155 pieces).
All 180 pieces passed on the third partition. On the independent tube,
the first visibility check passed all 64 Cartesian pieces. It added no planes
and reproduced the plain fan's 1.441% energy error in 0.744 s versus 0.634 s.

| Notch Tet10 route | Free DOFs | Cubic energy error | STEP total (s) | IGES total (s) |
|---|---:|---:|---:|---:|
| Four divisions, radial | 4,155 | 3.162% | 0.655 | 0.627 |
| Four divisions, targeted from grid | 4,017 | 3.168% | 0.909 | 0.900 |
| Five divisions, targeted from grid | 8,385 | 1.940% | 2.097 | 2.005 |
| Five divisions, targeted from radial partition | 9,429 | 1.884% | 2.053 | 2.103 |
| Prism, 1 mm | 13,839 | 0.243% | 0.892 | 0.831 |
| Gmsh, 1 mm | 5,529 | 0.426% | 0.583 | 0.588 |

These are single runs at fixed settings on the Ryzen 7 7730U. Other
configurations remain pending. The study uses straight-sided Tet10 elasticity
with E = 2.5 and Poisson ratio 0.25, manufactured displacement
u = (0.0001 x³, 0, 0) in centered coordinates, its body force and prescribed
displacement on every boundary node. The target relative energy error is 10%.
Both conventional routes achieved lower energy error in less total time.

Replay the opt-in cubic driver with an output path and `--iterative-study`.
It accepts at most 96 additional pieces from the starting partition and
checks the 10 s partition budget between OCC operations. It allows three
additional common splits and bounds the entire iterative worker at 30 s.
The measurements include the failed radial controls, per-round rejections,
per-face distances, shape distributions, assembly and solve times and worker
peak memory. [Full study](2026-12-01-notch-iterative.json)

## Coarse notch settings at 10% cubic energy error

The sweep compares Cartesian-start bounded repair at 1, 2, 3 and 4 grid
divisions with prism and Gmsh Delaunay at 1, 2, 3 and 4 mm. Every setting
uses three fresh workers on each of four imports. The holdout rotates the
same notched solid by 0.63 radians about the (1, 2, 3) axis through (1, 2, 3)
mm. Each route uses the cubic field above in centered world coordinates,
including on the rotated solid. All routes use straight-sided Tet10 elements.
Gmsh uses version 4.15.2, seed 1 and second-order linear nodes. Both
exchange formats enter each route directly.

A setting qualifies when all three workers pass the elasticity and geometry
checks. Each mesh must have positive conforming cells, one component,
the original face labels and adjacencies, and matching VTK skin readback.
The volume tolerance is 1%. Both sampled boundary distances must be at most
1% of the import's largest bounding-box extent. Rotation changes that extent.
The energy denominator integrates the analytic solution on the returned
mesh domain and is checked against an independent fourth moment.

Rank settings by median time from CAD inspection through final energy
integration. The worker wall column also includes process startup, imports
and teardown. The raw rows give generation, audit and setup, assembly,
solve, solver residual and worker peak RSS. The earlier five-division
measurements used a single worker per case and are outside this ranking.

| Import | Route | Fastest passing setting | Free DOFs | Energy error | Pipeline (s) | Worker wall (s) |
|---|---|---:|---:|---:|---:|---:|
| notch.step | Fan | 3 divisions | 1,455 | 6.04% | 0.333 | 1.224 |
| notch.step | Prism | 4 mm | 465 | 2.52% | 0.171 | 1.072 |
| notch.step | Gmsh | 1 mm | 5,529 | 0.43% | 0.590 | 1.504 |
| notch.iges | Fan | 3 divisions | 1,455 | 6.04% | 0.321 | 1.225 |
| notch.iges | Prism | 4 mm | 465 | 2.52% | 0.164 | 1.063 |
| notch.iges | Gmsh | 1 mm | 5,529 | 0.43% | 0.588 | 1.476 |
| rotated-notch.step | Fan | 3 divisions | 1,710 | 4.91% | 0.484 | 1.389 |
| rotated-notch.step | Prism | 4 mm | 477 | 3.69% | 0.175 | 1.071 |
| rotated-notch.step | Gmsh | 1 mm | 5,583 | 0.54% | 0.602 | 1.516 |
| rotated-notch.iges | Fan | 3 divisions | 1,710 | 4.76% | 0.474 | 1.365 |
| rotated-notch.iges | Prism | 4 mm | 1,341 | 2.74% | 0.203 | 1.090 |
| rotated-notch.iges | Gmsh | 1 mm | 5,685 | 0.54% | 0.591 | 1.476 |

One fan division stalled on all four imports. Two divisions passed the
geometry checks but missed the energy target (10.60% original, 13.20%
rotated). All 2–4 mm Gmsh meshes missed the sampled boundary-distance
tolerance. The 4 mm prism had the lowest median time on every import,
including process overhead. Rotated IGES needed 1,341 free DOFs on that
route, compared with 477 on rotated STEP.

Replay the cubic driver in the queued environment above with an output path
and `--coarse-notch`. The 144 rows include 84 passes, 48 tolerance misses
and 12 repair failures. The Ryzen 7 7730U ran the sweep. Other configurations
remain pending because this host has no outgoing agent links or configured
remote addresses. [Worker measurements](2026-12-01-coarse-notch.json)

### Local Gmsh sizing at 4 mm bulk size

The cubic notch comparison uses the corrected prism subdivision counts from
`c6a691be`. Gmsh 4.15.2 reads each STEP or IGES file directly. Its Delaunay
volume mesh uses seed 1 and affine Tet10 cells. The circle-edge tests use
the existing chord-control driver to set the number of segments on each CAD
arc from its radius, length and a 0.05 or 0.02 mm sag tolerance. The other
curves and the bulk retain the 4 mm size setting. A second series enables
Gmsh curvature sizing at 12 or 20 points per circle, with a zero lower
size bound and the same 4 mm upper bound. Uniform 4 mm is the control.

Each row below summarizes three fresh workers on the Ryzen 7 7730U. The
Gmsh rows use 0.05 mm sag on every import. Distance is the maximum sampled
in either direction. Pipeline and worker wall times and peak RSS are medians.
Both routes use the cubic load, energy denominator, VTK skin readback and
acceptance criteria above.

| Import | Route | Free DOFs | Energy error | Distance (mm) | Pipeline (s) | Worker wall (s) | RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|---:|
| notch.step | Prism | 465 | 2.52% | 0.0128 | 0.171 | 1.071 | 449.0 |
| notch.step | Gmsh | 714 | 2.50% | 0.0988 | 0.178 | 1.085 | 466.3 |
| notch.iges | Prism | 465 | 2.52% | 0.0128 | 0.163 | 1.063 | 448.5 |
| notch.iges | Gmsh | 714 | 2.50% | 0.0988 | 0.171 | 1.091 | 463.9 |
| rotated-notch.step | Prism | 477 | 3.69% | 0.0128 | 0.175 | 1.098 | 449.4 |
| rotated-notch.step | Gmsh | 708 | 3.64% | 0.0994 | 0.180 | 1.084 | 466.0 |
| rotated-notch.iges | Prism | 465 | 3.60% | 0.0128 | 0.164 | 1.057 | 448.5 |
| rotated-notch.iges | Gmsh | 672 | 4.20% | 0.0991 | 0.159 | 1.051 | 463.4 |

All 48 locally sized Gmsh workers and all 12 corrected prism workers passed.
All 12 uniform Gmsh workers missed the sampled geometry target. The
0.05 mm circle-edge setting removes the need for the earlier uniform 1 mm
mesh on these fixtures. The corrected prism uses fewer free DOFs on all
four imports. Other hardware configurations remain pending on this host.

Replay with the queued single-thread environment above, using
`demos/solver/cad_notch_gmsh.py` and an output JSON path. The
[worker measurements](2026-12-01-gmsh-local.json) include the control
failures, effective settings, CAD hashes, per-face geometry checks,
assembly and solve times, and peak RSS.

### Matched 0.015 mm notch fidelity

Both affine Tet10 routes passed the same 0.015 mm sampled two-sided limit
and 10% cubic energy tolerance on all four imports at a 4 mm bulk size.
The Gmsh rows use a 0.3 mm size callback on the cylinder and its bounding
curves, plus 0.005 mm transfinite sag on the circular rims. The native
route uses the same prism settings as above. Costs are medians of three
fresh workers on the Ryzen 7 7730U. Pipeline time includes geometry checks,
VTK readback, assembly and solve. Wall time includes worker startup.

| Import | Route | Free DOFs | Energy error | Max distance (mm) | Pipeline (s) | Wall (s) | Peak RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|---:|
| notch.step | prism10 | 465 | 2.52% | 0.01283 | 0.186 | 1.085 | 448.9 |
| notch.step | gmsh10 | 11655 | 0.59% | 0.00690 | 1.071 | 1.980 | 510.9 |
| notch.iges | prism10 | 465 | 2.52% | 0.01283 | 0.196 | 1.097 | 447.8 |
| notch.iges | gmsh10 | 11673 | 0.60% | 0.00690 | 0.976 | 1.915 | 508.8 |
| rotated-notch.step | prism10 | 477 | 3.69% | 0.01283 | 0.194 | 1.127 | 449.0 |
| rotated-notch.step | gmsh10 | 6867 | 1.53% | 0.00690 | 0.720 | 1.613 | 499.7 |
| rotated-notch.iges | prism10 | 465 | 3.60% | 0.01283 | 0.181 | 1.088 | 448.0 |
| rotated-notch.iges | gmsh10 | 7059 | 1.59% | 0.00948 | 0.702 | 1.637 | 496.9 |

Rim-only sag of 0.01 mm missed on all imports (0.076–0.091 mm). Adding a
0.5 mm cylinder size at the same sag reduced the maxima to 0.021–0.023 mm.
On the original STEP, the worst rim-only triangle spans the entire 4 mm
height on one side. A sample 26% up the cylinder lies 0.07820 mm from
the trimmed CAD face. The rim segmentation leaves that triangle free to
span a wider angle inside the face.

The independent cylinder check samples triangle barycentric grids with 8,
16 and 32 subdivisions and projects each point into the trimmed angular
and axial range. In reverse it samples the exact cylinder on nested grids
with four times as many angular as axial intervals and finds the closest
point on the tagged triangles. On the original STEP rim-only mesh, reverse
maxima rose from 0.07754 to 0.07793 to 0.07818 mm. The three forward maxima
agreed to five decimal places. These are sampled distances. The ordinary
per-face audit also runs on the planar faces and cap edges.

Replay with the single-thread queue environment above, using
`demos/solver/cad_notch_fidelity.py` and an output path. The
[worker records](2026-12-01-notch-fidelity.json) retain the eight misses,
all three sampling levels, worst triangle coordinates, energy results and
stage costs. Other hardware configurations remain pending.

The [curved Tet10 comparison](notch-curved.md) applies the same cubic load,
4 mm bulk spacing and acceptance limits to public quadratic prism meshes and
native quadratic Gmsh meshes on all four imports.
