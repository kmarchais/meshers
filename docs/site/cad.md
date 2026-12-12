---
icon: lucide/box
---

# Mesh a STEP or IGES solid

Meshers reads one watertight solid in millimetres. Each boundary face keeps its CAD number so you can apply a load to the right surface.

<div class="study-strip">
  <figure><img src="assets/playground/prism.svg" alt="Triangular end face in orange above two prismatic layers"><figcaption><strong>Translate</strong>Sweep a triangulated cap along a straight path.</figcaption></figure>
  <figure><img src="assets/playground/tube.svg" alt="Four layers of cells around an orange bore"><figcaption><strong>Stack</strong>Connect rings of quadrilaterals to form hexahedra.</figcaption></figure>
  <figure><img src="assets/playground/revolution.svg" alt="A circular profile swept around a torus"><figcaption><strong>Revolve</strong>Turn a profile through 360° around an axis.</figcaption></figure>
</div>

[Try the tube sweep](sweep.md) · [Surface only](#mesh-a-supported-cad-surface) · [Python and Rust](#run-the-same-mesher-from-python-or-rust)

## Choose a construction

| Shape in the exchange file | Method | Volume elements |
| --- | --- | --- |
| Translated polygonal caps, including through-holes. A right prism can also have cylindrical walls. | `prism` (default), `graded-prism` | Tet4 or Tet10 |
| Same prism, with fine features near circular rims or a need for more uniform tetrahedron shapes | `lattice-prism` | Tet4 |
| Concentric straight tube | `annular`, `annular-hex8` | Tet4 or Tet10 for `annular`, Hex8 for `annular-hex8` |
| Full ring torus or full-turn coaxial sleeve whose meridian clears the axis | `revolution` | Tet4 or Tet10 |
| Convex solid with straight edges and one distinct plane per face | `polyhedral`, `faceted` (experimental) | Tet4 or Tet10 |
| Convex solid with six planar quadrilateral faces and eight corners | `mapped`, `mapped-hex8` (experimental) | Tet4 or Tet10 for `mapped`, Hex8 for `mapped-hex8` |
| Axis-aligned faces in a shared local frame, including a rotated stair or a sealed rectangular cavity | `orthogonal` | Tet4 |
| General trimmed solid, such as a filleted bracket or loft | Unsupported | |

A through-hole can follow a prism from end to end. A blind bore changes the cross section, so the same sweep fails.

<details markdown="block"><summary>Recover tagged planar faces</summary>

Use `meshers.generate_cad("box.step", method="faceted", size=2)` or Rust `Method::Faceted` on a convex solid with up to 32 distinct planar faces and straight edges. The CAD reader checks the planes. Rust orders each polygon, triangulates it and checks those triangles against the Delaunay fill. Suppose a square face has the wrong diagonal. Splitting the requested diagonal at its midpoint replaces two triangles with four, all carrying the original tag. The next fill must contain those four triangles.

A missing triangle with all three edges present gets a centroid instead. Recovery stops after 64 splits. Meshers removes exterior cells, checks the oriented skin and bisects long edges until they meet the requested length. If a nearly flat seed cell has mean ratio below 1e-8, the convex route joins the recovered triangles to the mean of the input vertices. Diagnostics record `initial_missing_facets`, `recovery_splits` and `recovery_fan`. An input edge shorter than the requested spacing triggers plane clipping before recovery. A recovered mesh below 0.01 minimum MMG quality also falls back to clipping. Clipping uses `size` as background spacing and can return longer edges. Diagnostics report `backend="cad-polyhedral"` and the reason in `faceted_fallback`. If the solid exceeds the build's clipping limit, the call fails. Automatic routing does not select this method.

Rust callers with an existing closed triangle shell can use [recovery::recover](https://github.com/kmarchais/meshers/blob/main/crates/meshers-cad/src/recovery.rs) directly, including inward-oriented void walls. This requires a valid non-self-intersecting shell. Curved CAD trimming, self-intersection repair and guaranteed recovery of arbitrary constraints remain open. [Timing, quality and rejected cases](https://github.com/kmarchais/meshers/blob/main/benchmarks/cad/facet-recovery.md)

</details>

<details markdown="block"><summary>Prisms and local sizing</summary>

The prism reader identifies two caps related by one translation, follows their trim loops and samples each edge with its wall tag. A constrained Delaunay triangulation fills the material on the cap and leaves the holes open. The plain sweep translates those triangles along the rails and splits each triangular prism into three tetrahedra. On an oblique wall, ordering the split by position along the sweep axis selects the shorter diagonal and gives adjacent cells the same face. Use `axial_layers` with `prism` to set the number of intervals along the rail independently of the cap spacing. [Oblique diagonal construction and holdouts](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/generalization/oblique-holdout/diagonals.md)

Fine rim samples on one wall can make long, thin triangles if all columns have the same height. The graded sweep smooths the cap and wall triangulations and chooses intervals for each column from the local spacing. The lattice variant seeds the cap with a triangular lattice and staggers neighboring columns. It accepts `rim_growth` to increase spacing with distance from a circular rim. Across a narrow ligament, it can also insert the closest pair of points on two circular trims while retaining their seams. For a polygonal notch, the plain prism's `reentrant_sizing=(tip_spacing, growth)` refines the edges and cap interior around material angles above 180°. [Rim and ligament sizing](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/generalization/bore-clearance.md) · [Notch refinement and transfer](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/features/reentrant-sizing.md)

</details>

<details markdown="block"><summary>Tubes and solids of revolution</summary>

The annular methods build radial rows between the bore and the outer cylinder, then subdivide along the axis. The mesh wraps around the tube with shared nodes at the seam. The Hex8 grid interpolates the angular shift across the wall when the two imported seams differ and keeps the original endpoints on both axial seam rails. OCCT can recognize circular rims even on some spline-encoded exchanges. Acceptance depends on the recovered geometry. [Tilted and nearly coincident seams](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/2026-12-01/tube-hex8.md) · [Spline-encoded tube fixture](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/corpus/README.md)

The revolution method triangulates a meridian in radius and axial position, rotates it through a full turn and joins the last layer to the first. A sleeve can include straight meridian segments at different radii. Compatible rim seams can use a continuous angular offset across the meridian. Conflicting original trims retain distinct angular sectors, which can create thin cells. A horn torus reaches the axis and falls outside this construction. On circular sweeps, `chord_tolerance` limits the sag along each sampled curved direction. Measure distance across the whole face as well, especially on a torus that curves in two directions. [Sleeve seam recovery and elasticity](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/corpus/sleeve-transfer.md)

</details>

<details markdown="block"><summary>Plane clipping and structured grids</summary>

The polyhedral method treats each oriented face plane as a half-space and clips background tetrahedra against their intersection. It checks that every plane supports the entire solid. Coplanar split faces make the plane-to-tag assignment ambiguous. The standard cutter accepts eight planes, or 32 with the Rust `wide-constraints` feature. The background grid and final tetrahedra must both fit the budget. A thin solid in a large bounding box can exhaust the budget during clipping. [Tetrahedron and cut-cell quality](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/tetrahedron/README.md)

The mapped methods identify three pairs of opposite faces and interpolate a grid from the eight corners. The mean length of the four edges in each direction sets its interval count. Keep the trilinear cells with `mapped-hex8`, or select `mapped` to split each block into six conforming tetrahedra. For a stepped or hollow rectilinear part, the orthogonal method first collects the CAD planes in the part's local frame. It classifies the boxes between planes as material or void, grids the occupied boxes, and matches each exposed patch to its trimmed CAD face. This route accepts up to 32 faces and 100,000 boxes before subdivision. [Frustum study](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/frustum/README.md) · [Stair and cavity fixtures](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/generalization/study.md)

</details>

<details markdown="block"><summary>Limits of native CAD meshing</summary>

Open CASCADE reads and inspects the solid. Meshers generates the volume cells in Rust. For example, a right prism with a full-height cylindrical hole can be swept from its cap. A blind bore changes the cross section partway along the sweep and needs a different decomposition. Meshers reports unsupported geometry when no native method applies.

The prism methods use the Rust crate Spade to triangulate and refine the two-dimensional cap. Meshers builds the volume from that cap. The Python API no longer accepts `method="gmsh"` or `curvature_segments`. Use `method="auto"` for the supported families. The repository's comparison scripts run external meshers separately.

</details>

## Mesh a supported CAD surface

Meshers builds a seed, keeps the tagged triangles and remeshes the skin in Rust. It tries prism, annular, revolution, orthogonal and convex polyhedral constructions in order. A general loft fails this test.

**Check the reference surface.** The default tolerance is 5% of the target size. Meshers measures both sampled errors against the seed. Compare with the original CAD separately.

<details markdown="block"><summary>Surface calls and diagnostics</summary>

The prism seed needs one layer. Other methods may build a full volume. Inspect `seed_method` and `seed_seconds`.

```python
mesh = meshers.generate_cad_surface("benchmarks/cad/fixtures/plate.step", size=1.0)
bore = mesh.triangles[mesh.boundary_tags == 7]
print(len(mesh.triangles), mesh.diagnostics["maximum_surface_error_mm"])
```

In Rust, call `meshers_cad::generate_surface` with `SurfaceOptions::new(1.0)`. The surface is closed and wound counter-clockwise seen from outside. This route returns no volume cells.

If you already have a planar cap, annulus or meridian in memory, the lower-level Rust functions in `meshers_core::cad` accept those profiles directly. [Sweep functions and profile types](rust/meshers_core/cad/index.html)

</details>

## Run the same mesher from Python or Rust

<details markdown="block"><summary>Build requirements and tube examples</summary>

Use a wheel built from this checkout for Python 3.11 or later. The wheel loads its bundled Open CASCADE Technology (OCCT) libraries on the first CAD import. Implicit meshing can run without loading them. A Rust application links `meshers-cad` to an OCCT 8.0.x (or 7.9.x) SDK and runs without a Python interpreter. Python calls that same crate for all eleven native methods. The benchmark tools use Python OCP separately to construct fixtures and independently measure the resulting meshes. [Installation and development builds](contributing.md) · [Rust SDK setup](https://github.com/kmarchais/meshers/blob/7f16db02/crates/meshers-cad/README.md)

From the repository root, mesh the supplied tube with curved ten-node tetrahedra. Select the bore using its tag in **this** STEP fixture.

```python
import meshers

mesh = meshers.generate_cad(
    "benchmarks/cad/fixtures/tube.step", method="annular", size=0.5, order=2
)
bore = mesh.surface[mesh.boundary_tags == 4]
print(mesh.tetrahedra.shape, bore.shape, mesh.diagnostics["volume"])
```

In a Rust client with a dependency on `meshers-cad`, run this example from the same directory. The cells reference rows in `mesh.points` with zero-based indices.

```rust
use meshers_cad::{Cells, Method, Options, generate};
use std::path::Path;

fn main() -> Result<(), String> {
    let path = Path::new("benchmarks/cad/fixtures/tube.step");
    let options = Options { method: Method::Annular, order: 2, ..Options::new(0.5) };
    let mesh = generate(path, &options)?;
    if let Cells::Tet10(tets) = &mesh.cells {
        println!("{} Tet10 cells, volume {} mm³", tets.len(), mesh.diagnostics["volume"]);
    }
    Ok(())
}
```

</details>

## Improve an existing Tet4 patch in Rust

[Try a two-to-three swap](course-adaptation.md#is-a-third-tetrahedron-worth-it) and see when the worst cell improves.

<details markdown="block"><summary>Experimental cavity repair in Rust</summary>

The experimental [Rust implementation](https://github.com/kmarchais/meshers/blob/main/crates/meshers-core/src/cavity.rs) follows the serial improvement steps in [Marot and Remacle, algorithms 1 and 2](https://arxiv.org/abs/2008.08508v1). It tries moving an interior vertex toward its neighbors' centroid, then removing an interior edge. If neither improves the worst local cell, it grows a cavity around a poor tetrahedron and searches for a better filling with the same oriented boundary. The scheduled repair rejects edits that lower first-percentile gamma or increase the number of cells below the target. A smoothing step can shorten to meet both conditions.

```rust
// One edit, target quality 0.35, up to 500 search states per attempt.
let edits = meshers_core::cavity::improve_mesh(&mut points, &mut tets, 0.35, 1, 500)?;
```

Use a conforming, single-material Tet4 patch without internal constraints. Cell indices and counts can change. Recompute diagnostics after editing. The search stops at 32 vertices, a recursion limit or the state budget. An incomplete search leaves that cavity unchanged. This opt-in routine runs serially and rebuilds adjacency after each edit. It does not generate an initial mesh or run automatically during CAD import.

</details>

## Read the mesh your solver receives

<details markdown="block"><summary>Units, ordering and diagnostic limits</summary>

The reader requires a valid closed solid. Where the exchange supplies faces or shells, OCCT attempts sewing at a tolerance of `1e-5` mm and checks the correspondence to the original faces. After sewing, `diagnostics["repair"]` records the settings and time. Face tags start at one and refer to the current file's face map. A second export of the same part can number its faces differently.

- **Boundary conditions.** Match `boundary_tags` to the rows of `surface`. Where the mesh supplies named face constraints, `surface_for("face1")` selects facets by their CAD tag, and `feature_edges` finds edges between differently tagged facets. This distinction matters for adjacent coplanar trims that share vertices.
- **Element order.** Tet4 cells have Tri3 boundary faces. Tet10 cells share one midside node per edge, including the Tri6 boundary. Planar edges retain straight midpoints. Curved sweeps project the appropriate boundary nodes onto the recognized cylinder, sleeve or torus and check the curved Jacobian. Hex8 cells have outward Quad4 faces. The Hex8 check uses Bernstein coefficients to bound the trilinear map's Jacobian throughout each cell.
- **Budgets and diagnostics.** `size` is a target edge length. `max_tetrahedra` counts volume cells, including hexahedra on Hex8 routes. Use `diagnostics["volume"]` for the integrated signed mesh volume. On curved Tet10, the minimum MMG quality describes the corner tetrahedra. Check the curved Jacobian diagnostic as well. A positive volume alone cannot certify a curved cell.
- **Export.** With the Python `io` extra, `mesh.write_vtkhdf("volume.vtkhdf")` writes the volume grid. Pass `surface=True` to write the tagged skin. Read its `BoundaryTag` array when assigning CAD loads downstream. [Python mesh API](api/python.md) · [Rust mesh types](api/rust.md)

</details>

## Remeshing, experiments and solver evidence

<details markdown="block"><summary>Research methods and benchmark results</summary>

For an existing Tet4 seed with known implicit boundary constraints, `adapt_intersection` can refine or coarsen the mesh. The ported-shell repair first tries moving the three vertices of a failing face while checking the incident cells' orientation and quality and the incident boundary facets' sampled distance. If the move fails, it retries from the original coordinates with a larger neighborhood. The crossed-bore study uses vertex incidence and defers expensive wall checks until cheaper tests admit a candidate. Its archive measures saved native seeds, freshly generated seeds and direct HXT separately. [Adaptation API](api/python.md) · [Shell repair and crossed-bore results](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/features/reentrant-sizing.md)

For general B-spline parts, the research partition-fan driver cuts the solid with planes, triangulates shared interfaces once and preserves the source face IDs on the exterior. A linear program seeks a point inside each piece with positive clearance from every oriented facet plane. Joining that point to the shell triangles forms a tetrahedral fan. The driver rejects pieces without a visibility kernel. The radial subdivision experiment refines the fan while sharing edge nodes across pieces. These are repository examples for studying the limits of trimmed solids. [Partition construction, IGES trim recovery, quality trials and replay commands](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/partition/README.md)

Choose a mesh against the quantity of interest. For the pressure tube, the analytic Lamé solution sets a 1% bore-expansion target. The fastest tested qualifying STEP settings took 0.451 s through solve with the annular method and 0.767 s with HXT on the Ryzen 7 7730U. At equal 0.32 mm spacing HXT finished sooner. For notched-plate bending, Fedoo solves the candidate meshes and a separately refined scikit-fem solution supplies reference stresses and energy. For crossed bores, scikit-fem independently checks the repository's Tet10 elasticity solve. The studies retain tolerance misses and record which boundary distances were sampled. [Pressure-tube measurements](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/README.md) · [Notched-plate reference](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/partition/notch-fedoo-edges.md) · [Geometry and FEA comparisons across parts](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/generalization/low-error.md)

| Study | What the archived experiment measures |
| --- | --- |
| A singular corner, a short bevel or a perforated shell | Thermal flux and energy at reentrant edges, survival of the bevel and bore intersection, and separate face-area and wall-thickness checks on the shell. [Feature studies](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/features/README.md) |
| The cost of curved Tet10 elasticity | An optional assembly experiment checks all six midside coordinates for exact affine midpoints. Certified cells use a four-point stiffness rule, while curved cells retain the caller's quadrature. [Mixed quadrature and independent checks](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/partition/2026-12-01-notch-assembly.md) |
| Generation time and memory on large sweeps | Shared-edge numbering assigns one node per undirected edge during Tet10 elevation. Wall-clock and peak-memory measurements compare the production hash table with an experimental numbering scheme that reuses the sweep pattern. [Edge numbering and measured tradeoffs](https://github.com/kmarchais/meshers/blob/b169c000/benchmarks/cad/2026-12-01/sweep-edges/README.md) |

</details>
