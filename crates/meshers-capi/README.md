# Meshers C interface

`meshers-capi` builds the library `meshers` with a C interface, for C and C++ applications. The header is [`include/meshers.h`](include/meshers.h). The crate needs Rust 1.95 or later and nothing else.

What the interface covers:

- scalar fields from a callback or from a particle packing (spheres and instances of sampled level sets);
- tetrahedral meshes (Tet4 or Tet10) of the solid `field < 0` in a box, or of the rest of the box, with an optional size field;
- triangle surface meshes of the same solid, uniform or graded by a size field, and remeshing of a closed triangle surface;
- region labels by particle and the interface faces between regions;
- surface metrics, and files in VTK XML (`.vtu`), Abaqus and Tecplot ASCII formats.

## Build and install

From the repository root, this builds the release library and copies it with the header and the CMake package files into a prefix:

```sh
uv run --no-project tools/install_capi.py --prefix /path/to/prefix
```

The prefix then holds:

| Path | Content |
|---|---|
| `include/meshers.h` | the header |
| `lib/libmeshers.a` or `lib/meshers.lib` | static library |
| `lib/libmeshers.so`, `lib/libmeshers.dylib`, or `bin/meshers.dll` with `lib/meshers.dll.lib` | shared library |
| `lib/cmake/meshers/` | package files for `find_package(meshers CONFIG)` |

`--no-default-features` builds without the surface functions: `meshers_generate_surface` and `meshers_remesh_surface` then return `MESHERS_UNSUPPORTED`, and `meshers_has_surface_meshing()` returns 0.

To build without installing, run `cargo build --release -p meshers-capi`; the libraries are in `target/release`.

## Use from CMake

```cmake
find_package(meshers CONFIG REQUIRED)
target_link_libraries(application PRIVATE meshers::meshers)
```

Configure with `-DCMAKE_PREFIX_PATH=/path/to/prefix`. `meshers::meshers` is the static library with the system libraries it needs. Set `MESHERS_SHARED=ON` before `find_package` for the shared library; the target then defines `MESHERS_SHARED`, which the header needs on Windows. The targets `meshers::static` and `meshers::shared` are also available by name.

Without CMake, link the static library with the system libraries that `cargo rustc --release -p meshers-capi --lib -- --print=native-static-libs` lists.

On Windows the static library uses the C runtime of the application. A program linked to the shared library needs `meshers.dll` next to it or on `PATH`.

## Examples

[`examples/sphere.c`](examples/sphere.c) meshes a ball given by a callback and writes it. [`examples/sphere_pack.cpp`](examples/sphere_pack.cpp) wraps the handles in C++ owners, meshes an ellipsoid from a lambda, meshes three overlapping spheres, labels the cells by sphere and writes the result with its regions and interfaces.

```sh
cmake -S crates/meshers-capi/examples -B build/capi-examples \
      -DCMAKE_PREFIX_PATH=/path/to/prefix -DCMAKE_BUILD_TYPE=Release
cmake --build build/capi-examples --config Release
ctest --test-dir build/capi-examples -C Release --output-on-failure
```

## Conventions

- Every function that can fail returns a `meshers_status`; `meshers_last_error()` gives the message of the last failure on the calling thread. The version and last-error functions, `meshers_has_surface_meshing`, the `*_init` and `*_free` functions and the mesh accessors cannot fail; the accessors return NULL for an empty array.
- A Rust panic is caught at the boundary and reported as `MESHERS_PANIC`. This needs the default unwinding panic strategy: do not build the library with `panic = "abort"`.
- Option structs start with `struct_size`. Call the `*_init` function, then change fields. Compare `meshers_abi_version()` with `MESHERS_ABI_VERSION` before the first call when the library can be newer or older than the header.
- Handles are freed with the matching `*_free` function. Arrays returned by accessors belong to the mesh.
- A callback must return normally. A C++ exception or a `longjmp` leaving it is undefined behaviour.

## Limits

- `MESHERS_PHASE_BOTH` is reserved: there is no conforming mesh of the solid and its complement in one call. Mesh each phase separately, or mesh the solid and label its regions.
- Region interfaces follow cell faces. They are not cut along the exact surface where two particles meet.
- `meshers_remesh_surface` goes through the signed distance of the input, so it rounds creases sharper than the target edge length.
- The monitor reports the stage with a negative fraction. There is no progress fraction yet.
- The surface functions use the experimental surface modules of `meshers-core`.
- Files hold triangles and tetrahedra. Periodic node pairs are not written.

## Test

```sh
cargo test --release -p meshers-capi
cargo test --release -p meshers-capi --no-default-features
cargo clippy -p meshers-capi --all-targets -- -D warnings
```
