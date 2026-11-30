# Copyright (c) 2026 Kevin Marchais

"""Check Gmsh's layered Tet4 mesh and original face IDs on the pinned tube."""

import numpy as np
import pytest

from tools.cad_benchmark import FIXTURES, GMSH_VERSION, _gmsh_arrays

pytest.importorskip("scipy")
pytest.importorskip("vtkmodules")
from benchmarks.cad.metrics import measure
from demos.solver.cad_tube import solve_tube


def test_sweep_preserves_tube_layers_and_pressure_patches():
    try:
        gmsh = pytest.importorskip("gmsh")
    except OSError as error:
        pytest.skip(f"Gmsh runtime unavailable: {error}")
    if gmsh.__version__ != GMSH_VERSION:
        pytest.skip(f"Benchmark requires Gmsh {GMSH_VERSION}")
    arrays = _gmsh_arrays(gmsh, FIXTURES / "tube.step", 1.5, "gmsh-sweep")
    points, tets, _, tags = arrays
    assert measure("tube", *arrays)["valid"]
    assert solve_tube(*arrays)["boundary_tags"] == {
        "outer": 1,
        "top": 2,
        "bottom": 3,
        "inner": 4,
    }
    layers = 3
    np.testing.assert_allclose(np.unique(points[:, 2]), np.linspace(0, 4, layers + 1))
    assert len(tets) == 3 * layers * np.count_nonzero(tags == 3)
