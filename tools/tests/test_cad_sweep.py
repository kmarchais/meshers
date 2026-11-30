# Copyright (c) 2026 Kevin Marchais

"""Check Gmsh's layered Tet4 mesh and original face IDs on the pinned tube."""

import numpy as np
import pytest

from tools.cad_benchmark import FIXTURES, GMSH_VERSION, _gmsh_arrays, _summary

pytest.importorskip("scipy")
pytest.importorskip("vtkmodules")
from benchmarks.cad.metrics import measure
from demos.solver.cad_tube import solve_tube


@pytest.fixture
def gmsh_backend():
    try:
        gmsh = pytest.importorskip("gmsh")
    except OSError as error:
        pytest.skip(f"Gmsh runtime unavailable: {error}")
    if gmsh.__version__ != GMSH_VERSION:
        pytest.skip(f"Benchmark requires Gmsh {GMSH_VERSION}")
    return gmsh


def test_sweep_preserves_tube_layers_and_pressure_patches(gmsh_backend):
    arrays = _gmsh_arrays(gmsh_backend, FIXTURES / "tube.step", 1.5, "gmsh-sweep")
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


@pytest.mark.parametrize("ext", ["step", "iges"])
@pytest.mark.parametrize("route", ["gmsh-delaunay", "gmsh-hxt", "gmsh-sweep"])
def test_chord_control_on_imported_cap_rims(gmsh_backend, ext, route):
    sag = 0.02
    points, _, surface, tags = _gmsh_arrays(gmsh_backend, FIXTURES / f"tube.{ext}", 2, route, sag)
    # The wall triangulation shares these edges with the two imported caps.
    for tag, radius in ((1, 5), (4, 3)):
        walls = points[surface[tags == tag]]
        following = np.roll(walls, 1, axis=1)
        for z in (0, 4):
            rim = np.isclose(walls[:, :, 2], z) & np.isclose(following[:, :, 2], z)
            midpoints = 0.5 * (walls[rim] + following[rim])
            assert len(midpoints) >= 3
            assert np.max(radius - np.linalg.norm(midpoints[:, :2], axis=1)) <= sag + 1e-8


def test_quality_floor_applies_to_every_repeat():
    row = {
        "fixture": "plate.step",
        "route": "meshers",
        "size_mm": 2,
        "status": "ok",
        "metrics": {
            "two_sided_max_mm": 0.02,
            "relative_volume_error": 0.001,
            "mmg_quality": {"min": 0.08, "p05": 0.3},
            "nodes": 220,
            "tetrahedra": 750,
        },
        "import_to_array_seconds": 0.01,
        "peak_process_bytes": 1000,
    }
    improved = {**row, "metrics": {**row["metrics"], "mmg_quality": {"min": 0.2, "p05": 0.4}}}
    for floor, qualifies in ((0.08, True), (0.1, False)):
        fixed, fastest = _summary([row, improved], 0.1, 0.01, 2, minimum_quality=floor)
        assert fixed[0]["meets_geometry_target_every_repeat"] is qualifies
        assert (fastest[0]["fastest_qualifying_tested_setting"] is not None) is qualifies
