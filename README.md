# Meshers

[![Periodic gyroid sheet with triangulated walls and tagged box faces](docs/site/assets/gyroid.png)](https://kmarchais.github.io/meshers/)

Meshers generates tetrahedral meshes from implicit solids for finite element analysis. Use built-in TPMS fields or supply a function. Named intersections retain boundary labels and feature edges.

```sh
python -m pip install "meshers[io]"
```

```python
import meshers

mesh = meshers.generate("gyroid", band=(-0.5, 0.5), cells=12, periodic=(True, True, True))
mesh.write_vtkhdf("gyroid.vtkhdf")
```

Use `meshers` alone for NumPy arrays. Meshers 0.3.0 requires Python 3.11+. Install the `io` extra for VTKHDF export through VTK.

- [Documentation and examples](https://kmarchais.github.io/meshers/)
- [Python API](https://kmarchais.github.io/meshers/api/python/) · [Rust API](https://kmarchais.github.io/meshers/rust/meshers_core/)
- [Quality and limits](docs/site/quality.md) · [FEA verification](docs/site/solver-verification.md) · [Performance checks](docs/site/performance.md)

## STEP and IGES

The Rust crate `meshers-cad` reads STEP and IGES through Open CASCADE. Python calls the same Rust entry point. A Rust application can use the crate directly with the OCCT SDK.

Meshers reads one watertight STEP or IGES solid in millimetres. The default method sweeps a right or oblique prism with planar walls into linear tetrahedra. Right prisms also support cylindrical walls. For a concentric tube, use `method="annular"`. Ring tori and coaxial sleeves can use `"revolution"`. Convex solids with planar faces can use `"polyhedral"`. Curved walls use straight chords. The surface tags reference the imported CAD faces.

```python
import meshers

mesh = meshers.generate_cad("part.step", size=0.5)
mesh.write_vtkhdf("part.vtkhdf")  # Install the io extra for VTKHDF.
```

For a rectilinear part with steps or an enclosed cavity, use `method="orthogonal"`. For a more general STEP or IGES solid, `method="gmsh"` explicitly selects Gmsh HXT. Install the optional `gmsh` Python module to use it.

[CAD meshing algorithms](docs/site/cad.md) · [Rust CAD API and build instructions](crates/meshers-cad/README.md) · [CAD shape limits and face tags](docs/site/api/python.md#cad-solids) · [CAD benchmark and exchange files](benchmarks/cad/README.md) · [CAD coverage and FEA comparisons](benchmarks/cad/generalization/study.md)

## C and C++

The crate `meshers-capi` builds a static and a shared library with one C header. An application passes a field as a callback or as a packing of spheres and sampled level sets, and gets tetrahedra or triangles back as arrays. The crate `meshers-io` writes them to VTK XML, Abaqus and Tecplot ASCII files.

```sh
uv run --no-project tools/install_capi.py --prefix /path/to/prefix
```

[C interface](docs/site/c-api.md) · [Particle packings and file export](docs/site/particle-packings.md) · [Build, CMake and limits](crates/meshers-capi/README.md)

## Develop

Use uv, Python 3.11+, Rust 1.95+, a C++17 compiler and the Open CASCADE 8.0.x (or 7.9.x) development libraries.

```sh
uv sync --locked --all-packages --group docs
uv run pytest crates/meshers-python/tests tools/tests
uv run ruff check
uv run ruff format --check
uv run ty check
cargo test --locked --workspace --release
uv run --group docs python tools/build_docs.py
```

[Contributing](docs/site/contributing.md) · [Release checks](docs/site/release.md)

The **Microgen F-rep coverage** workflow builds a release wheel and checks four meshes after VTU export. To run the 69-case inventory, select **Run workflow** and choose **inventory**. The artifact records each case's geometry checks, native rejection, or audit error.

## License

Meshers is [MIT licensed](LICENSE). Python distributions include the bundled dependencies’ license notices.
