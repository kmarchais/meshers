# CUDA wall search for periodic splines

The CUDA kernel scores candidate wall positions in double precision. Rust
handles interior nodes and periodic seams in parallel, checks the wall
proposals and applies accepted moves in the original order. Omitting
`wall_search` keeps the standard CPU path.

## Run the comparison

Use a Python environment with the Meshers wheel built from this checkout,
NumPy and `warp-lang`. Warp provides the CUDA stream and device memory.
Build the kernel with the CUDA toolkit from the repository root.
On Windows use a Visual Studio developer shell.

```powershell
nvcc -O3 -std=c++20 -arch=native --fmad=false --shared demos/spline_cuda/wall_search.cu -o wall_search.dll
uv run --no-sync python -m demos.spline_cuda ./wall_search.dll
```

The example checks coordinates, tetrahedra, surface labels and periodic
pairs against an independently generated CPU mesh. Keep `--fmad=false`.
Rounding a close pair of scores differently can change the winning move.

## Use your own field

```python
from pathlib import Path

import meshers
from demos.spline_cuda.wall_search import wall_search

search = wall_search(Path("wall_search.dll"))
field = meshers.PeriodicSplineField(coefficients, wall_search=search)
mesh = meshers.generate(field, periodic=(True,) * 3, cells=32, geometry_tolerance=0.02)
```

Use cubic spline coefficients for a single negative region on the periodic
unit cube. The search needs at least two CPU workers. It does not handle
bands, local sizing, user constraints or adaptive size fields. Only load a
library you built or trust. The DLL runs in your Python process.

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
