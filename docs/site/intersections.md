# Named surfaces and curved domains

![Cut sphere with a teal spherical wall and a copper planar face. The triangles on each side share the rim.](assets/cut-sphere.png)

Each field names a boundary and keeps its negative side. Here `cut` labels the copper face at `z = 0.25`.

```python
import meshers

mesh = meshers.generate_intersection(
    {"sphere": lambda x, y, z: x * x + y * y + z * z - 0.7**2, "cut": lambda x, y, z: z - 0.25},
    bounds=(-0.8, 0.8, -0.8, 0.8, -0.8, 0.8),
    cells=24,
    optimize_passes=8,
    geometry_tolerance=0.02,
)
cut_triangles = mesh.surface_for("cut")
rim_edges = mesh.feature_edges
```

VTKHDF preserves the named surfaces, per-vertex `constraint_masks`, feature edges, chart coordinates and periodic metadata.

## Cut a gyroid into grains

![Gyroid sheet with a triangular mesh colored by grain.](assets/laguerre-gyroid.png)

The image uses 100 weighted sites in a unit cube. The sheet intersects 92 of
their cells. The example below uses just three sites so you can select the
interface between the first two.

Use `partition_laguerre` to split an existing nonperiodic Tet4 solid. Each grain
contains the points where its site minimizes squared distance minus weight.
Omit the weights for Voronoi cells, or pass squared radii from a sphere packing.

```python
import meshers
import numpy as np

sheet = meshers.generate("gyroid", band=(-0.1, 0.1), cells=24, threads=1)
centers = np.array([[0.25, 0.4, 0.5], [0.75, 0.6, 0.5], [0.35, 0.8, 0.2]])
radii = np.array([0.12, 0.19, 0.08])
grains = meshers.partition_laguerre(sheet, centers, radii**2)
first_grain = grains.tetrahedra[grains.regions == 0]
contact = grains.interfaces[(grains.interface_regions == [0, 1]).all(axis=1)]
```

Adjacent grains share node IDs. The normal of each interface triangle points
toward the higher site ID. Exterior triangles inherit the original boundary
tags. A site outside the solid can have an empty grain.

The default cut preserves the input triangles by subdividing them. A plane
passing close to a vertex can leave thin tetrahedra. Set
`max_surface_displacement=0` to improve the interior with a fixed exterior.
A positive distance also allows short edges on the exterior to collapse
and nodes to move along local tangent planes. The limit bounds cumulative
vertex travel in physical units. Nodes shared by grains stay on their bisectors.
Check grain volumes and element quality again after this step. The original
mesh's quality threshold applies only to the input. Periodic pairs, mapped
coordinates, constraint masks and Tet10 elements are unsupported.

## Map and pair the ends

| Geometry | What to supply | What the solver receives |
| --- | --- | --- |
| Straight periodic cell | `periodic` on matching axes | Low/high node pairs and box translations |
| Curved sector | An orientation-preserving, one-to-one `coordinate_map` and a rigid 4×4 low-to-high transform per periodic axis | Physical points, chart coordinates and transforms. Use the 3×3 rotation block for vector degrees of freedom. |
| Full turn | `closed_axes` on the periodic seam and the identity transform | Matching end triangles weld into an interior seam. The welded axis has no external pairs. |

The map acts on the background **before cutting**. Fields, bounds and cell counts use chart coordinates. [Cylinder and torus example](https://github.com/kmarchais/meshers/blob/main/crates/meshers-python/examples/curved_tpms.py)

## Adapt in physical coordinates

- **Mapped seed** — pass `adapt=True`, `inverse_map` and `physical_bounds`. Resolve each feature with positively oriented cells and meet `seed_tolerance` (default 0.01).
- **Existing Tet4 seed** — pass physical fields and matching masks to `adapt_intersection`. Physical adaptation uses one worker on nonperiodic solids. Returned `parameters` are physical coordinates.
- **Final mesh** — require `minimum_quality` and `geometry_tolerance`. Meshers samples walls and chart caps, including triangle interiors. Inspect `mapped_cap_errors` per cap. Check between-sample error and global self-intersections separately.

[Python options and limits](api/python.md) · [Quality checks](quality.md)

## Size an existing seed

Pass a physical target edge length to `adapt_intersection` as a batched
callback or a compiled field. For example, on a unit cube, request
shorter edges near the bottom with
`size_field=lambda x, y, z: np.where(z < 0.25, 0.06, 0.25)`.
Return one finite positive length per sample in the mesh coordinate units.
Use at least one adaptation iteration. The mesher resamples the field
as vertices move and applies the same length limits, gradation, geometry
and quality checks. Distant cells may change. Check the returned edges
before accepting a hard resolution requirement.

### Use lengths from solver cells

On a nonperiodic Tet4 seed, `seed.cells`, `seed.nodes` and `seed.faces`
use zero-based array rows. Keep this distinction when a solver has
separate external IDs. Select rows with `by_ids` or a boolean mask.

```python
cells = seed.cells
lower = cells.where(cells.centers[:, 2] < 0.25)
target = lower.size_field(0.06, outside=0.25)
adapted = meshers.adapt_intersection(
    seed,
    constraints,
    bounds=(0, 1) * 3,
    size_field=target,
)
```

Supply a scalar or one length per selected cell in coordinate units.
The smallest incident target wins at shared points. The exterior length
applies only outside all selected cells. Fields and selections check a
content digest of the coordinates, connectivity and labels. Rebuild them
when the mesh changes. This digest is separate from the host session's
integer revision. Use `seed.faces.named(name).cells` to select cells
touching a named boundary, or `lower.expand(1)` to add face neighbors.

## Transfer a solver field

For continuous nodal data on nonperiodic Tet4 meshes in the same frame
and units, use barycentric interpolation. For example, transfer a
temperature array in seed point order after adaptation.

```python
field = seed.nodes.field(temperatures, name="temperature", unit="K")
mapped = meshers.transfer(field, adapted, method="linear")
```

If a target point lies outside every source cell, the call raises
`UnmappedPointsError` with the missing target rows in `ids`. The caller
decides how to extend a field onto a changed domain.

For a nested subdivision, pass `method="parent", parents=parent_rows`.
Each entry identifies the source cell containing the corresponding
target cell. The transfer checks containment and source volume coverage.
To preserve integrals of cell averages, pass `method="conservative"`
and either parent rows or an overlap map from
`meshers.CellOverlaps.create(seed, adapted, old_ids, new_ids, volumes)`.
The caller supplies actual intersection volumes. The map checks both
volume totals but cannot infer where intersections occur. Pass
`materials=(old_labels, new_labels)` to reject cross-material overlaps.
Recompute stresses and other quantities that depend on the solution.
