# Changelog

## Unreleased

## 0.4.1

- Partition periodic Tet4 solids with `partition_laguerre`. Select the periodic axes and retain site IDs across seams, matching boundary triangles and node pairs.
- Set `quality_target` to enforce a minimum mean ratio after partitioning. Exact subdivision remains the default. Use `Partition.quality()` to inspect poor elements and grain volumes.
- Extract triangle meshes directly from implicit fields and struts with `generate_surface` in standard Python wheels. Check periodic caps and supply reference points to measure wall coverage.
- Grade struts by passing a radius at each segment endpoint to `StrutField`. A single radius still works.
- Build particle fields and remesh tagged triangle patches in Python with `ParticleBuilder` and `remesh_patches`.
- Mesh multi-solid STEP and IGES assemblies with `generate_assembly`. Solids must share an orthogonal frame or a parallel right-prism sweep axis. Shared faces retain both CAD labels.

## 0.4.0

- Generate volume meshes for supported STEP and IGES solids with `meshers.generate_cad`. Wheels bundle Open CASCADE 8.0.2 and load it on the first CAD call. Source builds require an Open CASCADE development SDK.
- Mesh round strut networks with analytic gradients and cut conforming Voronoi and Laguerre interfaces into nonperiodic Tet4 meshes in Rust.
- Add deterministic 3D Delaunay tetrahedralization of point sets and automatic CPU worker selection for implicit meshing.
- Preserve thin slots and films during lattice refinement. Check every boundary edge when sampling surface error and reject ambiguous Abaqus load surfaces.

- Add `remesh::adapt_with_size`, which caps the target edge length of the experimental surface remesher with a size field and gives a uniform mesh when the two length bounds are equal.
- Add `meshers_core::fields`: particle packings of spheres and sampled level sets with a spatial index and periodic images, region labels by particle and interface faces, including those on the seams of a periodic mesh.
- Particle ids may repeat: particles that share an id form one body (a clump), labelled as one region with no interface faces inside it.
- Add the `meshers-io` crate: writers for VTK XML (`.vtu`), Abaqus and Tecplot ASCII files with regions, boundary tags and interfaces where the format has them.
- Add `meshers_core::fields::TriangleDistance`, the signed distance to a closed triangle surface.
- Add the `meshers-capi` crate: a C interface (`meshers.h`, ABI version 2) for callback and particle fields, volume and surface meshing, surface remeshing, region labelling, surface metrics and file export, with a CMake package and C and C++ examples. The monitor gives no progress fraction yet.
- Add `meshers_core::patch_remesh` and `meshers_remesh_patches`: isotropic remeshing of a triangle surface made of tagged patches, such as a CAD tessellation, that keeps the boundaries between patches as sharp edges, projects every vertex onto the input, shortens edges where the input curves to meet a tolerance, and can split patches along creases above a feature angle. `meshers_surface_options` gains `feature_angle`.
- Add `meshers_cad::generate_surface` and `meshers.generate_cad_surface` to remesh the tagged skin of supported STEP and IGES solids in Rust.

## 0.3.1

- Guard implicit wall orientation during quality smoothing and repair, and swap flat box-cap diagonals before moving the implicit wall.
- Add common subexpression elimination, `sin`/`cos` fusion, and chunked signal checks to Cranelift-compiled fields.
- Batch crossing-edge root finding during implicit lattice and intersection clipping while preserving base node/tetrahedron ordering and enforcing `max_tetrahedra` during traversal.
- Add fused `value_and_gradient` / `values_and_gradients` evaluation, exact analytic tetrahedron quality gradients for interior vertex smoothing, and per-sample surface-move guards.
- Accelerate tetrahedral mesh adaptation (`tet_adapt`) topology and graph primitives (`FxHasher` face maps, CSR Dijkstra gradation, zero-allocation 2-3 swaps, specialized 3-2 edge removal) while preserving `0.3.0` mesh parity.

## 0.3.0

- Meshers now requires Python 3.11 or later. Python 3.10 users can install `meshers==0.2.1`.
- The `io` extra now installs VTK for VTKHDF export. Install it with `python -m pip install "meshers[io]==0.3.0"`.
- Linux ARM64 joins Linux x86-64, Windows x86-64 and both macOS architectures in the wheel builds.
- Periodic snapping preserves distinct background nodes. The mesher checks paired cap connectivity and guards against poorly shaped tetrahedra at periodic junctions.
- Geometry checks catch missing implicit components and folded quadratic tetrahedra. The solver regression checks the exported Schwarz P mesh against a 1% stiffness tolerance.

## 0.2 releases

- [0.2.1 release notes and artifacts](https://github.com/kmarchais/meshers/releases/tag/v0.2.1)
- [0.2.0 release notes and artifacts](https://github.com/kmarchais/meshers/releases/tag/v0.2.0)

## 0.1.0

- Rust/Python direct tetrahedral meshing of bounded implicit functions, TPMS
  bands, callable grading and blends, with compiled expressions and gradients.
- Named multi-constraint intersections through `generate_intersection`, retaining
  surface identities and intersection curves during construction.
- Coordinate maps and verified translation/rotation periodic end correspondence,
  with explicit transforms and metadata preserved in VTKHDF.
- Integrated constrained quality optimization and strict minimum-quality gates.
- Stronger boundary vertex-link validation and periodic snapping rollback.
- Consistent analytic gradients for built-in and compiled TPMS fields; fixes the
  macOS native/compiled comparison without relaxing its test tolerances.
- Robust classification/order of coincident cuts; fixes the original Microgen
  cylindrical fixture through separate TPMS/container constraints.
- Initial manufactured linear-elasticity refinement and affine patch verification.
- Wheel/source-distribution validation, executable examples and performance regression CI.

Scope: implicit tetrahedral meshing. CAD/BRep, general remeshing, universal
minimum-quality guarantees and a solver-qualified replacement for every
Microgen VTK/MMG workflow are not claimed. The constrained path currently uses
one worker and geometry acceptance is sampled rather than certified.
