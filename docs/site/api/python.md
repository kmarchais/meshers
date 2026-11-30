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

## Experimental CAD meshing

Install the `cad` extra on Python 3.11 through 3.14. Meshers reads one right prism from STEP or IGES. The cap can contain through-holes. CAD dimensions and the target spacing are in millimetres. Each surface triangle carries the one-based index of its imported Open CASCADE face in `boundary_tags`.

::: meshers.generate_cad

## Experimental surface build

Check `meshers.SURFACE_MESHING_AVAILABLE` before calling the triangle-only mesher. It requires a wheel built with the `experimental-surfaces` Cargo feature.

::: meshers.surface.generate_surface

::: meshers.surface.SurfaceMesh
