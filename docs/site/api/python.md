---
icon: simple/python
---

# Python API

<ol class="mesh-flow">
  <li><strong>Field</strong>Python callable or compiled expression</li>
  <li><strong>generate</strong>Set bounds, cells and geometry options</li>
  <li><strong>Mesh</strong>Read points, tetrahedra and surface arrays</li>
</ol>

The default wheel exposes volume meshing, field compilation and cancellation. `Field` is the callable type accepted by the mesher.

::: meshers.generate

`meshers.MAX_CONSTRAINTS` gives the named-constraint limit of the installed wheel.

::: meshers.generate_intersection

::: meshers.adapt_intersection

::: meshers.Mesh

::: meshers.compile_field

::: meshers.CompiledField
    options:
      members: ["__call__", "gradient", "values", "has_gradient", "node_count", "halfspaces", "polyhedral_regions", "intersection_fields", "sdf_intersection"]

::: meshers.CancellationToken

::: meshers.MeshingError

::: meshers.CancelledError

## CAD solids

[Choose a CAD algorithm and inspect the resulting mesh](../cad.md).

The Python wheel reads STEP and IGES through the native Open CASCADE reader. Coordinates use millimetres. Install `meshers[io]` for the VTKHDF export example. Choose a method for the solid in the exchange file.

| Method | Supported geometry |
| --- | --- |
| `prism` (default) | A right or oblique prism with planar walls, including through-holes. Right prisms also support cylindrical walls. |
| `graded-prism` | The same geometry as `prism`. Grades the cap edges and axial spacing near fine features to improve triangle shape. Supports Tet4 and Tet10. |
| `lattice-prism` | The same geometry as `prism`. Seeds a triangular lattice inside the cap and staggers neighboring columns through the solid. Returns Tet4 cells and tagged Tri3 faces. |
| `annular-hex8` | A concentric cylindrical tube. Returns Hex8 cells with outward tagged quads. Requires `order=1`. The cell budget counts hexahedra. |
| `annular` | A concentric cylindrical tube. Radial rows follow the inner and outer walls. |
| `revolution` | A ring torus or full-turn coaxial sleeve with straight meridian segments. Every wall spans a full turn. The meridian must clear the axis. |
| `polyhedral` | A convex solid with a distinct plane per face, such as a tetrahedron, bevelled block or frustum. |
| `mapped` | Experimental mapped grid for a convex solid bounded by six planar quadrilaterals. Subdivisions follow the mean CAD edge length in each of the three grid directions. |
| `mapped-hex8` | Experimental Hex8 output for the same six planar quadrilaterals. Use `order=1`. The returned `HexMesh.hexahedra` and tagged `surface` quads use VTK node order. The cell budget counts hexahedra. |
| `orthogonal` | A solid with three perpendicular face directions and straight trim edges aligned to its local axes. Supports reentrant corners, steps and enclosed cavities. Returns Tet4 cells. |
| `gmsh` | Optional Gmsh HXT for general single STEP or IGES solids, including trimmed curved surfaces and cavities. Returns Tet4 cells tagged with the original OCC face indices. |

For a polygonal `prism`, `reentrant_sizing=(0.008, 0.32)` requests 0.008 mm spacing at each cap corner where the material angle exceeds 180°, including corners of polygonal holes. The target grows by 0.32 mm per millimetre from the nearest such corner, up to `size`. The mesher grades the incident trim edges and refines the cap interior. Choose `axial_layers` separately to resolve variation along the extrusion.

For Tet4 stresses near a cylindrical wall, `lattice-prism` accepts `rim_growth` with `chord_tolerance`. The sag tolerance sets the arc subdivisions. A growth of 0.25 lets the target cap spacing increase by 0.25 mm for each millimetre away from a sampled rim, up to the bulk `size`. The sweep uses the resulting local cap spacing to choose the heights of its columns. Smaller growth values put more cells near the wall.

With `rim_growth`, the lattice also samples the closest points of two disjoint, full circular rims when the gap is smaller than `size`. It keeps each imported seam and skips an added point within half the target arc spacing of a seam or another retained point. [Twin-bore geometry and stress measurements](https://github.com/kmarchais/meshers/blob/7c7492a41fdcfd7b4c963b18b1b03b808e5b366a/benchmarks/cad/generalization/bore-clearance.md)

The default CAD output uses four-node tetrahedra (Tet4). Set `order=2` for ten-node tetrahedra (Tet10) and tagged six-node boundary triangles (Tri6). The convex planar `polyhedral` and `mapped` routes place a shared node at the midpoint of each physical edge, including the edges of tagged faces. The prism method supports planar walls and full-height circular walls with full or trimmed circular rims. Each curved wall uses the cylinder and rim center recognized on its imported OCC faces. Trimmed walls must have matching cap arcs joined by straight rails parallel to the sweep. Use `method="annular"` for a concentric tube or `method="revolution"` for a full ring torus or a supported coaxial sleeve. Sleeve boundary midpoints interpolate radius and axial position along each straight meridian segment, including at cap rims. The annular method projects wall-edge midpoints onto the inner and outer cylinders.

`size` sets the target spacing in millimetres. On circular profiles and sweeps, `chord_tolerance` limits the sag of an individual chord in each curved direction. A triangle spanning two curved directions can deviate further. Original one-based CAD face indices identify the boundary triangles. The full-turn sweep shares nodes across its angular seam.

```python
import meshers

mesh = meshers.generate_cad("frustum.step", method="polyhedral", size=1.5)
mesh.write_vtkhdf("frustum-surface.vtkhdf", surface=True)
```

For a right prism with a fine circular rim, `graded-prism` adjusts the axial spacing of each column to the nearby cap edges. It also smooths interior cap vertices and wall triangles while retaining the CAD trims and face tags. `size` sets the target spacing and `chord_tolerance` limits rim sampling. Use `prism` with `axial_layers` when you need equal-height layers.

An oblique prism has parallel polygonal caps related by one translation, with a single planar wall per profile edge and straight rails parallel to the translation. The target axial spacing is measured along the rails.

The polyhedral method requires a single closed convex solid with straight edges and one distinct planar support per face. Open CASCADE must identify each underlying curve as a line and each surface as a plane. A coplanar split gives two original face tags to one clipping plane, so the importer rejects it. A vertex within `1e-5` mm of an unrelated face plane also prevents an unambiguous fit.

Each face uses one constraint bit. The standard build accepts up to eight faces and a `wide-constraints` build accepts up to 32. The cutter uses 4 to 128 background intervals along each axis and applies `max_tetrahedra` to both the full background grid and its clipped output. A thin or rotated part can exhaust that budget in the surrounding box. Clipping can leave short edges and sliver tetrahedra. Meshers checks the returned signed volume against the CAD volume to relative tolerance `1e-7`. The diagnostics include both volumes and the minimum MMG quality. The surface VTKHDF file stores the one-based imported face tags in `BoundaryTag`.

The orthogonal method partitions the solid at its CAD planes before subdividing the occupied boxes. Each original trimmed face keeps its own tag. The route supports up to 32 faces and 100,000 boxes between the CAD planes. The tetrahedron budget bounds the final subdivision. Use `order=1` and leave `chord_tolerance`, `axial_layers`, and `rim_growth` unset.

Install the optional backend with `python -m pip install gmsh` alongside `meshers`. Choose `method="gmsh"` explicitly. Meshers validates and orients the Open CASCADE solid, transfers its BRep to HXT, and maps the output triangles back to the original face tags. Call it from the main thread with Gmsh uninitialized. This route checks the tetrahedron budget after HXT generates its mesh.

```python
mesh = meshers.generate_cad(
    "filleted-bracket.step",
    method="gmsh",
    size=2.0,
    curvature_segments=48,
)
```

In the Gmsh route, `size` sets the target spacing. With `curvature_segments`, Gmsh can reduce spacing on curved features to target that many segments per full turn. The setting controls sizing. Measure the resulting boundary distance if the analysis requires a specific tolerance. Use `order=1` and leave `chord_tolerance`, `axial_layers`, and `rim_growth` unset.

::: meshers.generate_cad

::: meshers.HexMesh

## Experimental surface build

Check `meshers.SURFACE_MESHING_AVAILABLE` before calling the triangle-only mesher. It requires a wheel built with the `experimental-surfaces` Cargo feature.

::: meshers.surface.generate_surface

::: meshers.surface.SurfaceMesh
