# Build the native CAD reader

Meshers uses Open CASCADE Technology (OCCT) for STEP and IGES import. Building
`meshers-cad` or the Python extension requires Rust 1.95+, a C++17 compiler,
and the OCCT 8.0.x (or 7.9.x) headers and shared libraries for your target architecture.
Python wheels include the OCCT runtime. The `meshers-core` crate builds with
Rust alone.

## Mesh a solid from Rust

From your Rust application's directory, add the crate from this checkout.

```sh
cargo add meshers-cad --path /path/to/meshers/crates/meshers-cad
```

The default method meshes a planar prism. To mesh a concentric tube with curved
Tet10 cells, select the annular method and order 2. Boundary tags identify the
one-based CAD face for each surface element.

```rust
use meshers_cad::{Cells, Method, Options, generate};
use std::path::Path;

fn main() -> Result<(), String> {
    let options = Options { method: Method::Annular, order: 2, ..Options::new(0.5) };
    let mesh = generate(Path::new("tube.step"), &options)?;
    if let Cells::Tet10(tets) = mesh.cells {
        println!("{} tetrahedra, {} boundary facets", tets.len(), mesh.boundary_tags.len());
    }
    Ok(())
}
```

## Mesh the surface of any solid

`generate_surface` returns a closed triangle surface of any valid solid with the
edges between its faces kept sharp and the CAD face number of each triangle.

```rust
use meshers_cad::{SurfaceOptions, generate_surface};
use std::path::Path;

fn main() -> Result<(), String> {
    let mesh = generate_surface(Path::new("bracket.step"), &SurfaceOptions::new(1.0))?;
    println!("{} triangles, {} CAD faces", mesh.triangles.len(), mesh.diagnostics["faces"]);
    Ok(())
}
```

## Use an installed SDK

On Debian or Ubuntu with OCCT 7.9+ or 8.0.x in the package repository, install
`libocct-data-exchange-dev`. Cargo searches `/usr/include/opencascade` and
the system linker searches the multiarch library directory.

For an SDK from conda-forge, run these commands from the repository root in
a shell with Rust and your platform compiler on the path.

```sh
micromamba create -y -n meshers-occt -c conda-forge 'occt=8.0.2=novtk_*'
micromamba activate meshers-occt
export OCCT_ROOT="$CONDA_PREFIX"
export LD_LIBRARY_PATH="$OCCT_ROOT/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
cargo test --locked -p meshers-cad
```

On macOS, set `DYLD_LIBRARY_PATH` to `$OCCT_ROOT/lib`. On Windows, use an
x64 MSVC developer shell and set `$env:OCCT_ROOT = "$env:CONDA_PREFIX/Library"`
in PowerShell. Include its `bin` directory on `PATH` for Rust executables.

For another SDK layout, set `OCCT_INCLUDE_DIR` to the directory containing
`Standard_Version.hxx` and `OCCT_LIB_DIR` to the directory containing the
OCCT libraries (`.lib` import libraries on Windows). These settings override
the `include/opencascade` and `lib` directories under `OCCT_ROOT`.

## Rebuild with the release OCCT source

The wheel builds use unmodified OCCT 8.0.2 under LGPL 2.1 with the Open CASCADE
exception. From this crate directory, build its SDK with CMake 3.24 or newer.

```sh
export OCCT_ROOT="$PWD/target/occt-sdk"
cmake -S occt -B target/occt-build -DCMAKE_INSTALL_PREFIX="$OCCT_ROOT"
cmake --build target/occt-build --config Release --parallel
```

CMake verifies the upstream archive's SHA-256 digest before compiling. To
use a modified OCCT tree, add `-DOCCT_SOURCE_DIR=/absolute/path/to/OCCT` to
the configure command in a fresh build directory. The Meshers release source
distribution supplies this tree in `vendor/occt-8.0.2-source.tar.gz`.

Set your runtime library path as above and rebuild the Rust client. To rebuild
the Python extension, run `python -m pip install .` from the directory
containing its `pyproject.toml`. A local Windows build also needs the SDK DLL
directory in the Python DLL search path. Call
`os.add_dll_directory(os.path.join(os.environ["OCCT_ROOT"], "bin"))` before
the first CAD call and retain the returned handle while using CAD.
The release workflow bundles and locates these DLLs automatically.
