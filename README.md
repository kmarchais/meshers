# Meshers

[![Periodic gyroid sheet with triangulated walls and tagged box faces](docs/site/assets/gyroid.png)](https://kmarchais.github.io/meshers/)

Meshers is a Rust library with a Python API for finite element meshing. Generate tetrahedra from a built-in periodic surface or your own implicit function, or [import a STEP or IGES solid](#step-and-iges). Named intersections retain boundary labels and feature edges.

## Mesh a periodic gyroid

Use Python 3.11 or later. Install `meshers` for NumPy arrays or add `io` for VTKHDF export through VTK.

```sh
python -m pip install "meshers[io]"
```

```python
import meshers

mesh = meshers.generate("gyroid", band=(-0.5, 0.5), cells=12, periodic=(True, True, True))
print(mesh.tetrahedra.shape, mesh.diagnostics["sampled_surface_error"])
mesh.write_vtkhdf("gyroid.vtkhdf")
```

The band selects the sheet between two level sets. Requesting periodicity on all three axes pairs nodes on opposite box faces for periodic boundary conditions.

- [Documentation and examples](https://kmarchais.github.io/meshers/)
- [Python API](https://kmarchais.github.io/meshers/api/python/) · [Rust API](https://kmarchais.github.io/meshers/rust/meshers_core/)

## Check the mesh before solving

A mesh can miss a thin feature even when every surviving face is close to the wall. For the gyroid, check both distances in `mesh.diagnostics` and [verify element orientation, quality and periodic pairs](docs/site/quality.md) after export.

- `sampled_surface_error` measures from samples on the mesh to the intended wall.
- `sampled_coverage_error` measures from samples on the intended wall back to the mesh.

To choose a resolution, refine the mesh until the quantity you need, such as displacement or effective stiffness, meets your error target. The [elasticity example](docs/site/solver-verification.md) measures displacement error against a known solution.

## Compare performance

On the development branch, `meshers.generate` chooses a CPU worker limit automatically. Inspect `mesh.diagnostics["threads"]` or pass `threads=1` for a serial baseline. The [CPU scaling study](benchmarks/cpu-scaling.md) varies that limit on the same input.

The [regression checks](docs/site/performance.md) track time, peak memory, geometry and element quality on seven fixtures. They pass `threads=1` to `meshers.generate`, so they can't tell you whether automatic selection is faster.

For an FEA comparison, include the cost of solving at the same accuracy. The [Schwarz P study](demos/solver/release-wheel/schwarz-matched-cost-20261118/README.md) times meshing, export, geometry checks and 12 solves at a 1% stiffness target. It also shows how changing the reference solution changes which meshes qualify.

## STEP and IGES

Use a [build from this checkout](docs/site/contributing.md) for CAD support. Open CASCADE reads one watertight solid in millimetres. The Rust crate `meshers-cad` generates the mesh and tags boundary faces with their original CAD face numbers. Python calls the same Rust code.

Run this example from the repository root. Face 4 is the bore of [this tube](benchmarks/cad/fixtures/tube.step).

```python
import meshers

mesh = meshers.generate_cad("benchmarks/cad/fixtures/tube.step", method="annular", size=0.5)
bore = mesh.surface[mesh.boundary_tags == 4]
print(bore.shape)
```

The default method meshes prisms. Use `method="auto"` to try the supported native methods. General trimmed solids such as filleted brackets remain unsupported. See the [shape and element table](docs/site/cad.md#choose-a-construction) for Tet4, Tet10 and Hex8 options.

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
