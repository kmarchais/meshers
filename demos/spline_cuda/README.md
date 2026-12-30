# CUDA meshing for periodic splines

Pass `wall_search` to accelerate a periodic cubic spline mesh. Leave it out
to use the CPU. The extension adds no dependency to the default installation.

| Stage | CUDA | Rust |
| --- | --- | --- |
| Lattice | Check for hidden walls and solve edge crossings | Split suspect edges, assign vertex IDs |
| Surface | Check facet centers, edge midpoints and folds | Score and split if any check is inconclusive |
| Vertices | Score and check wall moves and a share of interior moves | Optimize the remaining interior and periodic seams, apply each color in order |
| Validation | Pair matching faces and sample the coverage grid | Check pair orientation, connectivity, distance, volume and quality |

The lattice check samples same-side edges, including both candidate
diagonals on each boundary square. Suspected gaps trigger the full CPU
search. The host rechecks face matches on the final mesh when you request a component count.
Face pairing uses the CPU for meshes with more than 2²¹ points.

## Run the comparison

Use a Python environment with the Meshers wheel built from this checkout,
NumPy and `warp-lang`. Warp provides the CUDA stream and device memory.
Build the kernels with the CUDA toolkit from the repository root.
On Windows use a Visual Studio developer shell.

```powershell
nvcc -O3 -std=c++20 -arch=native --fmad=false --shared demos/spline_cuda/wall_search.cu -o wall_search.dll
uv run --no-sync python -m demos.spline_cuda ./wall_search.dll
```

Rebuild the DLL and the Meshers wheel together after updating the source.
To check all free interior vertices on CUDA, append `--interior-fraction 1`.
The example checks coordinates, tetrahedra, surface labels, periodic pairs,
component count and geometry diagnostics against a CPU mesh. Keep
`--fmad=false` for the FP64 kernels.
Rounding a close pair of scores differently can change the winning move.

## Use your own field

```python
from pathlib import Path

import meshers
from demos.spline_cuda.wall_search import wall_search

search = wall_search(Path("wall_search.dll"))
field = meshers.PeriodicSplineField(coefficients, wall_search=search)
mesh = meshers.generate(
    field,
    periodic=(True,) * 3,
    cells=32,
    geometry_tolerance=0.02,
    expected_components=1,
)
```

The GPU checks wall moves and processes interior vertices in the
first quarter of each independent set (color). CPU workers handle the
remaining interior vertices concurrently. They move periodic copies
together. Set `interior_fraction=0.0` for CPU interiors or `1.0` to send
all free interior vertices to CUDA. Time the full mesh on your machine
when choosing a split.

The CUDA search uses the same FP64 quality floor, determinant guard and
surface tolerance as the CPU. Only the trusted `prepare_vertices` hook
takes over local acceptance checks. Meshers still validates the final
mesh and checks wall candidates from older callbacks on the CPU.

For the Fedoo-Warp starting gyroid, set `cells=128` and
`max_tetrahedra=12_000_000` for the large case. The latter raises the
element budget without changing the geometry tolerance. Omit
`expected_components` if the intended number of solids is unknown.

Use cubic spline coefficients for a single negative region on the periodic
unit cube and at least two CPU workers. Bands, local sizing, constraints
and adaptive size fields remain unsupported. Load only a library you built
or trust. The DLL runs in your Python process.

## Fedoo-Warp gyroid study

The matching Fedoo-Warp example accepts a spline factory. Put the Meshers
checkout on the Python import path and set the factory before the first
`study.measure(field)` call.

```python
from functools import partial

study.spline_factory = partial(meshers.PeriodicSplineField, wall_search=search)
```

This accelerates the primary solid mesh and the volume fit for later designs.
The verification mesh and the pore mesh still run on CPU. Passing an
already meshed sheet reuses it.
