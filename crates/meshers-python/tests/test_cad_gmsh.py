# Copyright (c) 2026 Kevin Marchais

"""Exercise the optional Gmsh route with real STEP and IGES exchange files."""

import math
import signal
import sys
from concurrent.futures import ThreadPoolExecutor
from importlib import import_module
from pathlib import Path
from unittest.mock import Mock

import meshers
import numpy as np
import pytest
from meshers._meshers import face_components
from python_process import run_python
from test_cad_profile import (
    _box,
    _compound,
    _distance,
    _drill,
    _faces_in_file,
    _write,
    gp,
    ocp,
    primitives,
)


@pytest.fixture
def gmsh():
    try:
        return import_module("gmsh")
    except (ImportError, OSError) as error:
        pytest.skip(str(error))


@pytest.fixture
def box_path(tmp_path):
    path = tmp_path / "box.step"
    _write(_box(), path)
    return path


def _assert_conforming(mesh):
    tets = mesh.tetrahedra
    assert tets.shape[1] == 4
    assert len(np.unique(tets)) == len(mesh.points)
    p = mesh.points[tets]
    determinant = np.linalg.det(p[:, 1:] - p[:, :1])
    assert np.all(determinant > 0)
    assert mesh.diagnostics["volume"] == pytest.approx(determinant.sum() / 6)
    edge_sum = sum(((p[:, i] - p[:, j]) ** 2).sum(axis=1) for i in range(4) for j in range(i))
    quality = np.sqrt(432 * determinant**2 / edge_sum**3)
    assert mesh.diagnostics["minimum_mmg_quality"] == pytest.approx(quality.min())
    assert face_components(tets) == 1
    assert all(pairs.shape == (0, 2) for pairs in mesh.periodic_pairs)

    faces = tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    _, first, counts = np.unique(
        np.sort(faces, axis=1),
        axis=0,
        return_index=True,
        return_counts=True,
    )
    assert counts.max() == 2
    exterior = faces[first[counts == 1]]

    def cycle(triangle):
        return tuple(np.roll(triangle, -np.argmin(triangle)))

    assert len(mesh.surface) == len(exterior)
    assert set(map(cycle, mesh.surface)) == set(map(cycle, exterior))


def _assert_imported_tags(path, mesh):
    faces = _faces_in_file(path)
    np.testing.assert_array_equal(np.unique(mesh.boundary_tags), np.arange(1, len(faces) + 1))
    for tag, face in enumerate(faces, 1):
        ids = np.unique(mesh.surface[mesh.boundary_tags == tag])
        assert max(_distance(point, face) for point in mesh.points[ids]) < 1e-5


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_gmsh_blind_bore(tmp_path, gmsh, ext):
    path = tmp_path / ("blind-bore" + ext)
    _write(_drill(2.5, 3.5), path)
    with pytest.raises(ValueError, match="matching caps"):
        meshers.generate_cad(path, size=1)

    mesh = meshers.generate_cad(path, method="gmsh", size=0.8)
    assert mesh.diagnostics["backend"] == "cad-gmsh"
    assert mesh.diagnostics["gmsh_algorithm_3d"] == "HXT"
    assert mesh.diagnostics["gmsh_version"] == gmsh.__version__
    volume = 480 - 6 * math.pi
    assert mesh.diagnostics["cad_volume"] == pytest.approx(volume)
    assert mesh.diagnostics["volume"] == pytest.approx(volume, rel=0.003)
    _assert_conforming(mesh)
    _assert_imported_tags(path, mesh)
    assert not gmsh.isInitialized()


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_gmsh_retains_cavity(tmp_path, gmsh, ext):
    path = tmp_path / ("cavity" + ext)
    inner = primitives.BRepPrimAPI_MakeBox(gp.gp_Pnt(2, 3, 1), 4, 3, 2).Shape()
    _write(ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(_box(), inner).Shape(), path)
    with pytest.raises(ValueError, match="watertight shell"):
        meshers.generate_cad(path, size=1)
    mesh = meshers.generate_cad(path, method="gmsh", size=1)
    assert mesh.diagnostics["cad_volume"] == pytest.approx(456)
    assert mesh.diagnostics["volume"] == pytest.approx(456)
    centers = mesh.points[mesh.tetrahedra].mean(axis=1)
    assert not np.any(np.all((centers > [2, 3, 1]) & (centers < [6, 6, 3]), axis=1))
    _assert_conforming(mesh)
    _assert_imported_tags(path, mesh)
    assert not gmsh.isInitialized()


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_gmsh_rejects_multiple_bodies(tmp_path, gmsh, ext):
    path = tmp_path / ("two-bodies" + ext)
    other = primitives.BRepPrimAPI_MakeBox(gp.gp_Pnt(20, 0, 0), 2, 2, 2).Shape()
    _write(_compound(_box(), other), path)
    with pytest.raises(ValueError, match="one solid"):
        meshers.generate_cad(path, method="gmsh", size=1)
    assert not gmsh.isInitialized()


def test_gmsh_rejects_open_geometry(tmp_path, gmsh):
    path = tmp_path / "open.iges"
    _write(primitives.BRepPrimAPI_MakeBox(2, 3, 4).TopFace(), path)
    with pytest.raises(ValueError, match="watertight shell"):
        meshers.generate_cad(path, method="gmsh", size=1)
    assert not gmsh.isInitialized()


@pytest.mark.parametrize(
    "options",
    [
        {"order": 2},
        {"chord_tolerance": 0.1},
        {"rim_growth": 0.25},
        {"axial_layers": 2},
        {"curvature_segments": 0},
        {"curvature_segments": True},
        {"max_tetrahedra": 0},
        {"size": math.inf},
    ],
)
def test_gmsh_rejects_invalid_settings(box_path, options):
    settings = {"size": 1} | options
    with pytest.raises(ValueError, match=next(iter(options))):
        meshers.generate_cad(box_path, method="gmsh", **settings)


def test_gmsh_budget_and_finalize(gmsh, box_path):
    handler = signal.getsignal(signal.SIGINT)
    count = len(meshers.generate_cad(box_path, method="gmsh", size=1.5).tetrahedra)
    assert not gmsh.isInitialized()
    exact = meshers.generate_cad(box_path, method="gmsh", size=1.5, max_tetrahedra=count)
    assert len(exact.tetrahedra) == count
    budget_error = rf"{count} tetrahedra.*max_tetrahedra={count - 1}"
    with pytest.raises(meshers.MeshingError, match=budget_error):
        meshers.generate_cad(box_path, method="gmsh", size=1.5, max_tetrahedra=count - 1)
    assert not gmsh.isInitialized()
    assert signal.getsignal(signal.SIGINT) is handler


def test_gmsh_curvature_sizing_on_blind_bore(tmp_path, gmsh):
    path = tmp_path / "blind-bore.step"
    _write(_drill(2.5, 3.5), path)
    coarse = meshers.generate_cad(path, method="gmsh", size=2)
    fine = meshers.generate_cad(path, method="gmsh", size=2, curvature_segments=48)
    assert not gmsh.isInitialized()
    assert fine.diagnostics["curvature_segments"] == 48
    assert len(fine.tetrahedra) > len(coarse.tetrahedra)
    _assert_conforming(fine)
    _assert_imported_tags(path, fine)


def test_gmsh_releases_resources_on_api_error(gmsh, box_path, monkeypatch):
    fail = Mock(side_effect=Exception("forced Gmsh import error"))
    with monkeypatch.context() as patch:
        patch.setattr(gmsh.model.occ, "importShapes", fail)
        with pytest.raises(meshers.MeshingError, match="forced Gmsh import error"):
            meshers.generate_cad(box_path, method="gmsh", size=2)
    assert not gmsh.isInitialized()
    assert not Path(fail.call_args.args[0]).exists()
    assert meshers.generate_cad(box_path, method="gmsh", size=2).diagnostics["volume"] == 480


def test_gmsh_preserves_an_initialized_session(gmsh, box_path):
    gmsh.initialize(readConfigFiles=False, interruptible=False)
    try:
        gmsh.model.add("caller")
        tag = gmsh.model.occ.addBox(0, 0, 0, 2, 2, 2)
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        with pytest.raises(meshers.MeshingError, match="requires Gmsh to be uninitialized"):
            meshers.generate_cad(box_path, method="gmsh", size=2)
        assert gmsh.isInitialized()
        assert gmsh.model.getCurrent() == "caller"
        assert gmsh.model.getEntities(3) == [(3, tag)]
        assert gmsh.option.getNumber("Mesh.ElementOrder") == 2
    finally:
        gmsh.finalize()


def test_gmsh_requires_the_main_thread(gmsh, box_path):
    with ThreadPoolExecutor(max_workers=1) as pool:
        run = pool.submit(meshers.generate_cad, box_path, method="gmsh", size=2)
        with pytest.raises(meshers.MeshingError, match="requires the main thread"):
            run.result()
    assert not gmsh.isInitialized()


@pytest.mark.usefixtures("gmsh")
def test_gmsh_import_without_ocp(box_path):
    run_python(
        "-c",
        """
import sys
sys.modules["OCP"] = None
import meshers

mesh = meshers.generate_cad(sys.argv[1], method="gmsh", size=2)
assert mesh.diagnostics["cad_volume"] == 480
assert set(mesh.boundary_tags) == set(range(1, 7))
""",
        str(box_path),
    )


def test_gmsh_optional_for_native_cad(box_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "gmsh", None)
    assert meshers.generate_cad(box_path, size=2).diagnostics["backend"] == "cad-prism"
    with pytest.raises(ModuleNotFoundError, match="optional Gmsh module"):
        meshers.generate_cad(box_path, method="gmsh", size=2)
