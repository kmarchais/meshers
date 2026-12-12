# Copyright (c) 2026 Kevin Marchais

"""Check solver connectivity, face tags, and signed volume on imported CAD solids."""

from pathlib import Path

import meshers
import numpy as np
import pytest
from python_process import run_python

FIXTURES = Path(__file__).resolve().parents[3] / "benchmarks" / "cad" / "fixtures"


def test_all_builtin_routes_without_python_cad_packages():
    run_python(
        "-c",
        """
import sys
from pathlib import Path

sys.modules["OCP"] = sys.modules["gmsh"] = None
import meshers

# Linux exposes both SDK-linked and wheel-repaired library names in procfs.
maps = Path("/proc/self/maps")
if maps.exists():
    implicit = meshers.generate("gyroid", cells=8)
    assert len(implicit.tetrahedra) > 0
    assert "libTKDESTEP" not in maps.read_text()

for method, case, order in (
    ("prism", "plate", 2),
    ("graded-prism", "plate", 2),
    ("lattice-prism", "plate", 1),
    ("annular", "tube", 2),
    ("annular-hex8", "tube", 1),
    ("revolution", "tube", 1),
    ("polyhedral", "box", 2),
    ("faceted", "box", 2),
    ("mapped", "box", 2),
    ("mapped-hex8", "box", 1),
    ("orthogonal", "box", 1),
):
    path = Path(sys.argv[1]) / (case + ".step")
    mesh = meshers.generate_cad(path, method=method, size=1, order=order)
    if maps.exists():
        assert "libTKDESTEP" in maps.read_text()
    assert mesh.diagnostics["backend"] == "cad-" + method
    assert len(mesh.boundary_tags) == len(mesh.surface) > 0
    assert mesh.boundary_tags.min() == 1
    assert mesh.diagnostics["volume"] > 0
    if isinstance(mesh, meshers.HexMesh):
        assert mesh.hexahedra.shape[1] == 8 and mesh.surface.shape[1] == 4
    elif order == 2:
        assert mesh.tetrahedra.shape[1] == 10 and mesh.surface.shape[1] == 6
    else:
        assert mesh.tetrahedra.shape[1] == 4 and mesh.surface.shape[1] == 3
""",
        str(FIXTURES),
    )


@pytest.mark.parametrize("suffix", ["step", "iges"])
@pytest.mark.parametrize(
    ("case", "volume", "faces"),
    [("box", 384, 6), ("tube", 64 * np.pi, 4), ("plate", 384 - 9 * np.pi, 7)],
)
def test_cad_solid(case, volume, faces, suffix):
    mesh = meshers.generate_cad(FIXTURES / f"{case}.{suffix}", size=0.5)
    tets = mesh.tetrahedra
    p = mesh.points[tets]
    det = np.linalg.det(p[:, 1:] - p[:, :1])
    assert np.all(det > 0)
    assert len(np.unique(tets)) == len(mesh.points)
    assert mesh.diagnostics["volume"] == pytest.approx(det.sum() / 6)
    assert mesh.diagnostics["volume"] == pytest.approx(volume, rel=0.007)
    assert np.array_equal(np.unique(mesh.boundary_tags), np.arange(1, faces + 1))
    edge_sum = sum(((p[:, i] - p[:, j]) ** 2).sum(axis=1) for i in range(4) for j in range(i))
    mmg = np.sqrt(432 * det**2 / edge_sum**3)
    assert mesh.diagnostics["minimum_mmg_quality"] == pytest.approx(mmg.min())
    oriented = tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    _, ids, counts = np.unique(
        np.sort(oriented, axis=1),
        axis=0,
        return_index=True,
        return_counts=True,
    )
    assert np.max(counts) == 2

    def canonical(tri):
        return tuple(np.roll(tri, -np.argmin(tri)))

    exterior = oriented[ids[counts == 1]]
    assert len(mesh.surface) == len(exterior)
    assert {canonical(tri) for tri in exterior} == {canonical(tri) for tri in mesh.surface}


@pytest.mark.parametrize("suffix", ["step", "iges"])
@pytest.mark.parametrize(
    ("case", "volume", "faces"),
    [("box", 384, 6), ("tube", 64 * np.pi, 4), ("plate", 384 - 9 * np.pi, 7)],
)
def test_cad_surface(case, volume, faces, suffix):
    mesh = meshers.generate_cad_surface(FIXTURES / f"{case}.{suffix}", size=1.0)
    tolerance = 0.05
    assert len(mesh.boundary_tags) == len(mesh.triangles) > 0
    assert np.array_equal(np.unique(mesh.boundary_tags), np.arange(1, faces + 1))
    directed = mesh.triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
    assert len({tuple(e) for e in directed}) == len(directed)
    assert {tuple(e) for e in directed} == {tuple(e) for e in directed[:, ::-1]}
    p = mesh.points[mesh.triangles]
    signed = np.einsum("ij,ij->i", p[:, 0], np.cross(p[:, 1], p[:, 2])).sum() / 6
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum() / 2
    assert mesh.diagnostics["volume"] == pytest.approx(signed)
    assert abs(signed - volume) <= 1.2 * tolerance * area
    assert mesh.diagnostics["maximum_surface_error_mm"] <= tolerance
    assert mesh.diagnostics["maximum_coverage_error_mm"] <= tolerance
    if case == "box":
        assert signed == pytest.approx(384, abs=1e-9)


def test_cad_surface_rejects_bad_options():
    with pytest.raises(ValueError, match="size"):
        meshers.generate_cad_surface(FIXTURES / "box.step", size=0)
    with pytest.raises(meshers.MeshingError, match="max_triangles"):
        meshers.generate_cad_surface(FIXTURES / "box.step", size=1, max_triangles=10)


def test_cad_budget():
    with pytest.raises((meshers.MeshingError, ValueError), match=r"budget|max_tetrahedra"):
        meshers.generate_cad(FIXTURES / "tube.step", size=0.25, max_tetrahedra=4)


@pytest.mark.parametrize("size", [0, -1, np.inf, np.nan])
def test_cad_size(size):
    with pytest.raises(ValueError, match="size"):
        meshers.generate_cad(FIXTURES / "box.step", size=size)


def test_cad_boundary_export(tmp_path):
    pv = pytest.importorskip("pyvista")
    mesh = meshers.generate_cad(FIXTURES / "plate.iges", size=0.8)
    for surface in (True, False):
        path = tmp_path / f"cad-{surface}.vtkhdf"
        mesh.write_vtkhdf(path, surface=surface)
        reopened = pv.read(path)
        cells = mesh.surface if surface else mesh.tetrahedra
        np.testing.assert_array_equal(reopened.points, mesh.points)
        np.testing.assert_array_equal(reopened.cell_connectivity.reshape(cells.shape), cells)
        if surface:
            np.testing.assert_array_equal(reopened.cell_data["BoundaryTag"], mesh.boundary_tags)
        else:
            assert reopened.cell_data["Volume"].sum() == pytest.approx(mesh.diagnostics["volume"])


@pytest.mark.parametrize("suffix", ["step", "iges"])
def test_annular_mesh_uses_imported_circular_faces(suffix):
    mesh = meshers.generate_cad(FIXTURES / f"tube.{suffix}", size=0.5, method="annular")
    sectors = 63
    polygon_area = sectors / 2 * np.sin(2 * np.pi / sectors) * (5**2 - 3**2)
    assert mesh.diagnostics["volume"] == pytest.approx(4 * polygon_area)
    assert len(mesh.tetrahedra) == 6 * sectors * 4 * 8
    tri = mesh.points[mesh.surface]
    for tag, radius in [(1, 5), (4, 3)]:
        np.testing.assert_allclose(
            np.linalg.norm(tri[mesh.boundary_tags == tag, :, :2], axis=2),
            radius,
        )
    for tag, z in [(2, 4), (3, 0)]:
        np.testing.assert_allclose(tri[mesh.boundary_tags == tag, :, 2], z)


def test_annular_requires_concentric_walls():
    with pytest.raises(ValueError, match="cylindrical walls"):
        meshers.generate_cad(FIXTURES / "plate.step", size=0.5, method="annular")


def test_annular_budget():
    with pytest.raises(meshers.MeshingError, match="max_tetrahedra"):
        meshers.generate_cad(
            FIXTURES / "tube.step",
            size=1e-14,
            max_tetrahedra=50,
            method="annular",
        )


def test_cad_unknown_method():
    with pytest.raises(ValueError, match="method"):
        meshers.generate_cad(FIXTURES / "box.step", size=1, method="unknown")


@pytest.mark.parametrize("method", ["prism", "annular"])
@pytest.mark.parametrize("sag", [0.1, 0.008])
def test_circular_chord_error_on_returned_walls(method, sag):
    mesh = meshers.generate_cad(FIXTURES / "tube.step", size=2, chord_tolerance=sag, method=method)
    for tag, radius in ((1, 5), (4, 3)):
        tri = mesh.points[mesh.surface[mesh.boundary_tags == tag]]
        midpoints = 0.5 * (tri + np.roll(tri, 1, axis=1))
        assert (radius - np.linalg.norm(midpoints[:, :, :2], axis=2)).max() <= sag + 1e-10


@pytest.mark.parametrize("sag", [-1, 0, np.inf, np.nan])
def test_invalid_cad_chord_tolerance(sag):
    with pytest.raises(ValueError, match="chord_tolerance"):
        meshers.generate_cad(FIXTURES / "plate.iges", size=1, chord_tolerance=sag)


@pytest.mark.parametrize(
    "filename",
    ["tube.step", "tube.iges", "tilted-offset-tube.step", "tilted-offset-tube.iges"],
)
@pytest.mark.parametrize(("method", "order"), [("annular", 2), ("annular-hex8", 1), ("prism", 1)])
def test_imported_axial_sizing(filename, method, order):
    for size, layers in ((4.0, 1), (3.999999, 2), (2.0, 2), (0.25, 16)):
        mesh = meshers.generate_cad(FIXTURES / filename, size=size, method=method, order=order)
        if method == "annular-hex8":
            assert mesh.diagnostics["grid_cells"][2] == layers
        else:
            assert mesh.diagnostics["layers"] == layers


@pytest.mark.parametrize("extension", ["step", "iges"])
def test_rotated_notch_integer_spacing(extension):
    for size, layers, segments in ((4.0, 1, 2), (3.999999, 2, 3), (0.25, 16, 32)):
        mesh = meshers.generate_cad(FIXTURES / f"rotated-notch.{extension}", size=size)
        assert mesh.diagnostics["layers"] == layers
        for tag in (1, 7):  # The two 8 mm straight profile edges.
            assert np.count_nonzero(mesh.boundary_tags == tag) == 2 * layers * segments


def test_straight_size_ratio():
    pytest.importorskip("OCP")
    straight_size_ratio = pytest.importorskip("tools.cad_reference.exchange").straight_size_ratio

    # Eight nominal intervals, with either exchange noise or a real length increase.
    for size in (0.25, 4.0):
        assert np.ceil(straight_size_ratio(8 * size + 1e-9, size)) == 8
        assert np.ceil(straight_size_ratio(8 * size + 2e-8, size)) == 9
    # The fractional cap still resolves a real excess on a tiny part.
    assert np.ceil(straight_size_ratio(8.000001e-12, 1e-12)) == 9
    assert np.isinf(straight_size_ratio(4.0, float.fromhex("0x1p-1074")))
    assert straight_size_ratio(4.0, float.fromhex("0x1.fffffffffffffp1023")) < 1


@pytest.mark.parametrize("suffix", ["step", "iges"])
def test_reentrant_refinement_follows_material_side(suffix):
    case = FIXTURES.parent / "features" / f"reentrant-corner.{suffix}"
    mesh = meshers.generate_cad(case, size=0.5, axial_layers=1, reentrant_sizing=(0.008, 0.21))
    assert mesh.diagnostics["reentrant_corners"] == 1
    assert mesh.diagnostics["volume"] == pytest.approx(48)
    base = mesh.points[abs(mesh.points[:, 2]) < 1e-8, :2]
    near = np.linalg.norm(base, axis=1)
    assert 0.005 < near[near > 1e-8].min() < 0.014
    off_axis = base[(np.abs(base) > 1e-6).all(axis=1)]
    assert np.linalg.norm(off_axis, axis=1).min() < 0.03
    hole = FIXTURES.parent / "generalization" / "oblique-holdout" / f"skew-polygonal-hole.{suffix}"
    mesh = meshers.generate_cad(hole, size=1.5, reentrant_sizing=(0.12, 0.25), order=2)
    assert mesh.diagnostics["reentrant_corners"] == 3
    assert mesh.tetrahedra.shape[1] == 10
    assert mesh.diagnostics["volume"] == pytest.approx(70.2)
    np.testing.assert_array_equal(np.unique(mesh.boundary_tags), np.arange(1, 10))


def test_reentrant_sizing_admission_and_budget():
    box = FIXTURES / "box.step"
    for pair in [(0, 0.2), (0.01, np.inf), (2, 0.2), (True, 0.1)]:
        with pytest.raises(ValueError, match="reentrant_sizing"):
            meshers.generate_cad(box, size=1, reentrant_sizing=pair)
    with pytest.raises(ValueError, match="polygonal"):
        meshers.generate_cad(FIXTURES / "tube.step", size=1, reentrant_sizing=(0.1, 0.2))
    case = FIXTURES.parent / "features" / "sharp-v-notch.step"
    with pytest.raises((meshers.MeshingError, ValueError), match=r"budget|max_tetrahedra"):
        meshers.generate_cad(case, size=1, reentrant_sizing=(0.001, 0.05), max_tetrahedra=900)
    ordinary = meshers.generate_cad(box, size=1)
    convex = meshers.generate_cad(box, size=1, reentrant_sizing=(0.01, 0.2))
    assert convex.diagnostics["reentrant_corners"] == 0
    np.testing.assert_array_equal(ordinary.points, convex.points)
    np.testing.assert_array_equal(ordinary.tetrahedra, convex.tetrahedra)


@pytest.mark.parametrize(
    ("case", "expected_route"),
    [("tube", "annular"), ("plate", "prism"), ("box", "prism")],
)
def test_generate_cad_auto_routes(case, expected_route):
    mesh = meshers.generate_cad(FIXTURES / f"{case}.step", size=1, method="auto")
    assert mesh.diagnostics["auto_method"] == expected_route
    assert mesh.diagnostics["backend"] == f"cad-{expected_route}"
    assert mesh.diagnostics["volume"] > 0


def test_cad_rejects_external_mesher():
    with pytest.raises(ValueError, match="Unsupported CAD method"):
        meshers.generate_cad(
            FIXTURES / "box.step",
            size=1,
            method="gmsh",  # ty: ignore[invalid-argument-type]
        )


def test_auto_exhausts_only_native_routes(monkeypatch):
    attempts = []

    def unsupported(_path, method, *_args: object):
        attempts.append(method)
        raise ValueError

    monkeypatch.setattr("meshers._meshers.generate_cad", unsupported)
    with pytest.raises(ValueError, match=r"No built-in CAD route supports box\.step"):
        meshers.generate_cad(FIXTURES / "box.step", size=1, method="auto")
    assert attempts == ["annular", "prism", "revolution", "orthogonal", "mapped", "polyhedral"]
