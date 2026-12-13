---
icon: lucide/scan-line
---

# Check the mesh before a solve

<div class="guide-pair" markdown="block">

<figure class="guide-figure" id="quality-section">
  <img src="assets/gyroid-quality-poor.webp" alt="The 46 gyroid tetrahedra with shape quality up to 0.10">
  <canvas width="1248" height="1248" hidden aria-label="Filtered gyroid tetrahedra" role="img"></canvas>
  <fieldset class="mesh-slider shape-range" hidden>
  <legend>Shape quality range</legend>
  <div class="range-values"><label for="shape-min">Minimum <output for="shape-min">0.00</output></label><label for="shape-max">Maximum <output for="shape-max">0.10</output></label></div>
  <div class="range-track">
  <input id="shape-min" type="range" min="0" max="1" step="0.01" value="0">
  <input id="shape-max" type="range" min="0" max="1" step="0.01" value="0.10">
  </div>
  </fieldset>
  <figcaption><span role="status">46 of 3,367 cells in range.</span> Shape quality · 0 <span class="quality-scale"></span> 1.</figcaption>
</figure>

<div markdown="block">

**Tetrahedron shape quality** measures the cell’s volume as a fraction of the volume of a regular tetrahedron with the same root-mean-square edge length. A regular cell scores 1. A sliver approaches 0 even if all six edges are long. Uniform scaling leaves the score unchanged.

For volume *V* and root-mean-square edge length *L*, the normalized volume ratio is **6√2 |V| / L³**. Check signed volume separately for orientation. [MMG’s isotropic tetrahedron measure](https://github.com/MmgTools/mmg/blob/v5.8.0/src/mmg3d/inlined_functions_3d_private.h#L287-L354)

Generate this specimen with Meshers 0.2.1.

```python
import meshers as mrs

mesh = mrs.generate(
    "gyroid",
    cells=8,
    band=(-0.5, 0.5),
    periodic=(True,) * 3,
    geometry_tolerance=0.05,
    optimize_passes=0,
)
```

</div>
</div>

## Flatten a tetrahedron

<figure class="guide-figure" data-guide="quality">
  <div class="guide-diagram"><img src="assets/playground/quality.svg" alt="Regular tetrahedron beside a flattened tetrahedron"></div>
  <div class="guide-control mesh-slider"><label for="quality-setting">Apex height</label><output for="quality-setting"></output><input id="quality-setting" type="range" min="1" max="100" value="5"></div>
  <figcaption>Shape quality · 0 <span class="quality-scale"></span> 1. Flattening the second cell preserves its base and reduces its volume.</figcaption>
</figure>

## Pair opposite faces

<figure class="guide-figure">
  <img src="assets/playground/pairs.svg" alt="Dashed lines join each node on the low x face to its periodic image on the high x face.">
  <figcaption>Each dashed line connects two nodes with the same y and z coordinates, one box length apart in x.</figcaption>
</figure>

<script type="module" src="assets/guide-controls.js"></script>

| Inspect | What to check |
| --- | --- |
| Orientation | Positive signed Tet4 volumes. For Tet10, exported `Volume` integrates the curved mapping. |
| Shape | `minimum_quality` rejects a nonempty mesh below your floor. Tet10 `CornerMMGQuality` describes its linear parent. |
| Boundaries | Tag 0 marks implicit faces. Tags 1/2, 3/4 and 5/6 mark low/high x, y and z caps. `sampled_surface_error` describes the linear parent. Curved faces need their own distance audit. |
| Periodicity | Request matching axes explicitly. Check `periodic_pairs` against the intended translation or [rigid transform](intersections.md). Transform the shift vectors if you transform the mesh. |
| Solver accuracy | Refine the mesh and measure the change in the physical quantity you need. [Elasticity example](solver-verification.md) |

## Missing material

Set `expected_components` on the development branch to catch a lost island or severed ligament, even when every surviving element has positive volume.

- Meshers counts groups connected across triangular faces **before** joining periodic images. Vertex or edge contact does not join groups.
- Two defects can preserve the count. Use per-component volume and probes in thin features to check identity.
- A sampled-empty Tet10 result has connectivity shapes `(0, 10)` and `(0, 6)`. Require a positive component count when empty output would be an error.

## Topology and curved orientation

Meshers checks boundary edge incidence and vertex links, and retries cuts if snapping pinches the boundary. Periodic copies roll back together.

During Tet10 elevation and fitting, the development branch bisects regions where determinant bounds cannot rule out a fold. A fold or unresolved bound reduces the correction or rejects the fit. `minimum_jacobian_ratio` reports only sampled points.

## Geometry measures

<figure class="guide-figure">
  <img src="assets/playground/coverage.svg" alt="All four mesh samples lie on the true exterior. Samples on a missing circular wall fall far from the mesh boundary.">
  <figcaption>The mesh fills the dashed hole. Sampling its outer edges gives zero error. Start at the hole instead and the arrows reveal the missing wall.</figcaption>
</figure>

<details markdown="block"><summary>How the wall distances are computed</summary>

`sampled_surface_error` is the largest distance from a facet sample to the wall, measured by walking from the sample to the wall rather than by `|f| / |grad f|`. A walk that reaches the wall bounds the distance from above whether or not the field is a distance function. A sample whose first-order estimate is under a quarter of `geometry_tolerance` keeps that estimate, as does a walk that does not converge. `geometry_tolerance` gates the result. A sample in a box plane of an adaptive mesh is measured within that plane, unless the solid passes the plane by less than that. Across a periodic plane the wall of the next cell counts as the wall inside does, so both images of a sample measure alike.

`sampled_coverage_error` measures the other direction: from the wall of the solid, sampled where lines twice finer than the lattice cross it, three times with adaptation, to the meshed wall. Only this measure sees a feature the mesh lost or a crease it cut across. On the lattice path, an edge whose ends have sharply different wall normals is checked for a fold between them: where the normal jumps over a short step, the refinement places its node in the fold, or part of the way down when the elements around the edge would flatten. Adaptive meshing does not do this yet. It is reported, capped at four tolerances, and does not reject a mesh.

Periodic images have bitwise identical coordinates in the plane of their faces, in linear and quadratic output. A lattice node snapped onto the wall is projected once for all its images, and every later operation moves images by the same steps.

</details>

## Volume of linear meshes

With every vertex on the wall, flat facets lie inside a convex wall and the mesh loses volume. On linear meshes each wall vertex therefore moves along the wall normal by the mean offset of its facets, by at most half of `geometry_tolerance`, and stays in its box planes. Wall vertices of a Tet4 mesh are then close to the wall, not on it. `balanced_wall_vertices` counts them. Quadratic meshes are unchanged.

## Quality recovery and narrow gaps

<details markdown="block"><summary>Local repair, geometry tradeoffs and fold checks</summary>

A mesh below `minimum_quality` is remeshed locally: short edges collapse, long ones split, interior edges and faces swap. A wall edge swaps for the other diagonal of its two facets where the solid is convex along it and the new facets stay within `geometry_tolerance` of the wall. Two triangles on the same nonperiodic box face can also swap diagonals to improve the incident tetrahedra. Both triangles keep their cap label and the cap stays flat. With a quality floor set, the same operations also work on the elements below an MMG quality of 0.2 (`improved_elements`), and are kept when the final checks accept the result. Without a floor, the mesh is returned as cut.

If the floor is still missed, a last resort trades geometry for shape around the poor elements. Two crossings of the wall with one box edge merge, a crossing next to a box corner slides along its edge, and other wall vertices may leave the wall. Vertices stay in their box planes, periodic images move alike, and the result stays within `geometry_tolerance`. Each move is accepted on the samples and the measure of the final geometry check. `defeaturing_moves` counts these moves and `generate` emits a `UserWarning` when it is nonzero.

On a scalar wall, positive tetrahedron volumes and small surface distances can still hide a reversed triangle. When quality recovery slides a wall vertex, Meshers checks the incident triangles against the outward field normal at their centroids. With a quality floor set, smoothing rejects a move that would turn an outward-facing wall triangle inward. Volume balancing rechecks the triangles its moves change. On the lower wall of a band, the outward direction points toward decreasing field values.

</details>

The section below cuts through the tilted plane from issue #34 at `y = 0.70`. Both meshes use eight cells per axis, a quality floor of 0.2 and a distance tolerance of 0.03. In Meshers 0.3.0 the six red faces fold back toward the bottom of the box. Swapping cap diagonals lets repair meet the quality floor without moving any vertex off this plane.

![Six reversed wall triangles in Meshers 0.3.0 and zero after repair, with a section through the fold](assets/tilted-plane-repair.png)

<details markdown="block"><summary>When a gap is missed or adaptation fails</summary>

Before cutting, lattice edges that hide a wall crossing deeper than a quarter of `geometry_tolerance` are split, so a gap or film thinner than a cell gets its own nodes. `refined_lattice_edges` counts the splits. The search samples lattice edges: it sees gaps and films, not a ligament or channel thinner than a cell that passes between edges. It covers plain fields; meshes with a supplied background, retained constraints or half-spaces skip it, as they skip volume balancing and the coverage measure.

Where the search does not run, an element left outside the solid by more than `geometry_tolerance` is removed when the boundary stays valid (`removed_bridging_elements`), otherwise the mesh is rejected. An adapted mesh with such an element is refused.

When the final checks refuse an adapted mesh of a plain field, `generate` returns the uniform lattice mesh of the same field, without the requested sizes or layers, sets `adaptation_abandoned` and emits a `UserWarning`. Meshes with retained constraints or half-spaces raise `MeshingError` instead.

</details>

Invalid options raise `ValueError`. A failed meshing gate raises `MeshingError`. [Python API](api/python.md)
