# Meshers for Python

Generate tetrahedral meshes from bounded implicit solids and STEP or IGES files. Use NumPy arrays directly for analysis, or install the `io` extra to export VTKHDF.

```sh
python -m pip install "meshers[io]"
```

```python
import meshers

mesh = meshers.generate("gyroid", band=(-0.5, 0.5), cells=24, periodic=(True, True, True))
points, tetrahedra = mesh.points, mesh.tetrahedra
mesh.write_vtkhdf("gyroid.vtkhdf")
```

Meshers 0.3.0 requires CPython 3.11+. The `io` extra installs VTK for VTKHDF export. Python 3.10 users can install `meshers==0.2.1`. Source builds require Rust 1.95+, a C++17 compiler, and the Open CASCADE 7.9.x development libraries.

Use `meshers.generate_cad("part.step", size=1.0)` for a prism at 1 mm spacing. The wheel includes the native CAD reader. Use `method="auto"` to try the supported native methods.

- [Fields and grading](https://kmarchais.github.io/meshers/fields/) — built-in TPMS or a pointwise function with compiled gradients.
- [Named intersections](https://kmarchais.github.io/meshers/intersections/) — label cut faces and preserve periodic correspondence.
- [Quality and limits](https://kmarchais.github.io/meshers/quality/) — inspect orientation, retained material and sampled boundary error.
- [Python API](https://kmarchais.github.io/meshers/api/python/) — options, arrays, exceptions and cancellation.

Arrays own their storage. Editing the points or connectivity can invalidate diagnostics and boundary metadata.
