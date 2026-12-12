---
icon: lucide/file-code-2
---

# C and C++ interface

The crate `meshers-capi` builds a static and a shared library named `meshers` with one header, `meshers.h`. A C or C++ application gives a field as a callback or a particle packing, and gets tetrahedra or triangles back as arrays. The library needs Rust 1.95+ to build and has no runtime dependency.

## Build, install and link

Run this from the repository root. It builds the release library and copies the header, the libraries and the CMake package files into the prefix.

```sh
uv run --no-project tools/install_capi.py --prefix /path/to/prefix
```

```cmake
find_package(meshers CONFIG REQUIRED)
target_link_libraries(application PRIVATE meshers::meshers)
```

Configure the application with `-DCMAKE_PREFIX_PATH=/path/to/prefix`. `meshers::meshers` is the static library. Set `MESHERS_SHARED=ON` before `find_package` to link the shared library instead. On Windows, put `meshers.dll` next to the program or on `PATH`. [Install layout and linking without CMake](https://github.com/kmarchais/meshers/blob/main/crates/meshers-capi/README.md)

## Mesh a field given by a callback

The solid is where the field is negative. The callback receives a batch of points and writes one value per point.

```c
#include <meshers.h>
#include <stdio.h>

static int ball(void *user, size_t count, const double *points, double *values, double *gradients)
{
    (void)user;
    (void)gradients; /* NULL: has_gradient is 0 */
    for (size_t i = 0; i < count; ++i) {
        const double x = points[3 * i] - 0.5, y = points[3 * i + 1] - 0.5, z = points[3 * i + 2] - 0.5;
        values[i] = x * x + y * y + z * z - 0.09;
    }
    return 0; /* non-zero cancels the call */
}

int main(void)
{
    meshers_callback_field callback;
    meshers_callback_field_init(&callback);
    callback.evaluate = ball;
    callback.thread_safe = 1;

    meshers_field *field = NULL;
    meshers_mesh *mesh = NULL;
    meshers_volume_options options;
    meshers_volume_options_init(&options); /* unit box, 24 cells per axis, Tet4 */

    if (meshers_field_from_callback(&callback, &field) != MESHERS_OK ||
        meshers_generate_volume(field, NULL, &options, &mesh) != MESHERS_OK ||
        meshers_mesh_write(mesh, "ball.vtu", MESHERS_FORMAT_AUTO) != MESHERS_OK) {
        fprintf(stderr, "%s\n", meshers_last_error());
        meshers_mesh_free(mesh);
        meshers_field_free(field);
        return 1;
    }
    printf("%zu tetrahedra\n", meshers_mesh_cell_count(mesh));
    meshers_mesh_free(mesh);
    meshers_field_free(field);
    return 0;
}
```

The mesh gives its arrays through accessors: `meshers_mesh_points`, `meshers_mesh_cells`, `meshers_mesh_boundary_triangles` and `meshers_mesh_boundary_tags`. Tag 0 is the wall of the solid and tags 1 to 6 are the box faces x−, x+, y−, y+, z−, z+. `meshers_mesh_diagnostics` returns the volume, the worst cell quality and the sampled wall error of a generated mesh. [C example](https://github.com/kmarchais/meshers/blob/main/crates/meshers-capi/examples/sphere.c) · [C++ example with owners and a lambda field](https://github.com/kmarchais/meshers/blob/main/crates/meshers-capi/examples/sphere_pack.cpp)

## What the interface provides

| Task | Functions |
| --- | --- |
| Field from a callback | `meshers_field_from_callback` |
| Field of spheres and sampled level sets | `meshers_particles_*`, see [particle packings](particle-packings.md) |
| Tet4 or Tet10 mesh of the solid, or of the rest of the box | `meshers_generate_volume` |
| Triangle surface, uniform or graded by a size field | `meshers_generate_surface` |
| Remesh a closed triangle surface | `meshers_remesh_surface` |
| Remesh a surface of tagged patches, such as a CAD tessellation, keeping their boundaries sharp | `meshers_remesh_patches` |
| Regions by particle and interface faces | `meshers_mesh_label_regions` |
| Edge lengths, quality, closedness and topology of a surface | `meshers_surface_metrics_compute` |
| Write a mesh to VTK XML, Abaqus or Tecplot ASCII | `meshers_mesh_write` |

A size field is a second field whose value is the target edge length. `meshers_generate_volume` uses it when `adapt` is 1. The surface functions use it when `remesh` is 1, clamped to `[min_length, max_length]`; set both lengths to the same value for a uniform surface mesh.

## Rules of the boundary

- **Status.** Every function that can fail returns a `meshers_status`. `meshers_last_error()` returns the message of the last failure on the calling thread. The functions that cannot fail return their value directly: `meshers_abi_version`, `meshers_version`, `meshers_has_surface_meshing`, `meshers_last_error`, the `*_init` and `*_free` functions, and the mesh accessors, which return 0 or NULL for a NULL mesh and NULL for an empty array.
- **Versions.** Option structs start with `struct_size`. Call the matching `*_init` function, then change the fields you need. Result structs (`meshers_diagnostics`, `meshers_surface_metrics`) start with `struct_size` too: set it to `sizeof`, and on return it holds the number of bytes the library wrote. Compare `meshers_abi_version()` with `MESHERS_ABI_VERSION` before the first call if the library and the header can come from different releases.
- **Units.** Coordinates and lengths are doubles in your units. A zero tolerance or length means the documented default, which is relative to the box.
- **Ownership.** Free fields, particle builders and meshes with their `*_free` function. Accessor arrays belong to the mesh. Input arrays are copied.
- **Threads.** Functions can be called from several threads. Meshing evaluates the field from worker threads; with `thread_safe = 0` the library serialises the callback.
- **Callbacks.** A callback must return normally. Return non-zero to cancel, from the field callback or from the monitor; the call then returns `MESHERS_CANCELLED`.
- **Panics.** An internal panic is caught and returned as `MESHERS_PANIC`.

## Limits

- The monitor is called with the stage name and a negative fraction. A progress fraction is not available yet.
- `meshers_remesh_surface` rebuilds the surface from the signed distance of the input. It rounds creases sharper than the target edge length and loses features thinner than a sampling cell. To keep the edges of a CAD part, tessellate its faces, tag each triangle with its face and call `meshers_remesh_patches`. [C example](https://github.com/kmarchais/meshers/blob/main/crates/meshers-capi/examples/patches.c)
- The surface functions rely on the experimental surface modules of `meshers-core`. A library built with `--no-default-features` leaves them out, and `meshers_has_surface_meshing()` returns 0.
- The mesh of a volume call can change with the number of threads. Set `threads` for a repeatable mesh.
