# Python API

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

Install `meshers[cad]` on Python 3.11 through 3.14 to read STEP and IGES in millimetres. For the VTKHDF export below, install `meshers[cad,io]`. The default `prism` method accepts right prisms, including parts with through-holes. For a concentric cylindrical tube, `annular` aligns the mesh with the bore. For a bevelled block, tetrahedron or frustum, select the experimental polyhedral method.

```python
import meshers

mesh = meshers.generate_cad("frustum.step", method="polyhedral", size=1.5)
mesh.write_vtkhdf("frustum-surface.vtkhdf", surface=True)
```

The polyhedral method requires a single closed convex solid with straight edges and one distinct planar support per face. Open CASCADE must identify each underlying curve as a line and each surface as a plane. A coplanar split gives two original face tags to one clipping plane, so the importer rejects it. A vertex within `1e-5` mm of an unrelated face plane also prevents an unambiguous fit.

Each face uses one constraint bit. The standard build accepts up to eight faces and a `wide-constraints` build accepts up to 32. The cutter uses 4 to 128 background intervals along each axis and applies `max_tetrahedra` to both the full background grid and its clipped output. A thin or rotated part can exhaust that budget in the surrounding box. Clipping can leave short edges and sliver tetrahedra. Meshers checks the returned signed volume against the CAD volume to relative tolerance `1e-7`. The diagnostics include both volumes and the minimum MMG quality. The surface VTKHDF file stores the one-based imported face tags in `BoundaryTag`.

::: meshers.generate_cad

## Experimental surface build

Check `meshers.SURFACE_MESHING_AVAILABLE` before calling the triangle-only mesher. It requires a wheel built with the `experimental-surfaces` Cargo feature.

::: meshers.surface.generate_surface

::: meshers.surface.SurfaceMesh
