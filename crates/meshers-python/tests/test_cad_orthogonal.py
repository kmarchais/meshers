# Copyright (c) 2026 Kevin Marchais

"""Check rectilinear CAD cells, cavity walls, and exported face tags."""

from pathlib import Path

import meshers
import numpy as np
import pytest

GENERALIZATION = Path(__file__).resolve().parents[3] / "benchmarks" / "cad" / "generalization"


def _write(solid, path, ocp):
    if path.suffix == ".step":
        writer = ocp.STEPControl.STEPControl_Writer()
        assert (
            writer.Transfer(solid, ocp.STEPControl.STEPControl_AsIs)
            == ocp.IFSelect.IFSelect_RetDone
        )
        assert writer.Write(str(path)) == ocp.IFSelect.IFSelect_RetDone
    else:
        writer = ocp.IGESControl.IGESControl_Writer("MM", 1)
        assert writer.AddShape(solid)
        assert writer.Write(str(path))


def _box(ocp, origin, dimensions):
    return ocp.BRepPrimAPI.BRepPrimAPI_MakeBox(ocp.gp.gp_Pnt(*origin), *dimensions).Shape()


def _housing(ocp):
    exterior = _box(ocp, (0, 0, 0), (28, 21, 15))
    cavity = _box(ocp, (4, 3.5, 3), (17, 12, 8))
    return ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(exterior, cavity).Shape()


def _assert_conforming(mesh, volume):
    points = mesh.points[mesh.tetrahedra]
    det = np.linalg.det(points[:, 1:] - points[:, :1])
    assert np.all(det > 0)
    assert det.sum() / 6 == pytest.approx(volume, rel=1e-8)
    assert (
        len(np.unique(mesh.tetrahedra)) == len(np.unique(mesh.points, axis=0)) == len(mesh.points)
    )
    edges2 = sum(
        ((points[:, i] - points[:, j]) ** 2).sum(axis=1) for i in range(4) for j in range(i)
    )
    assert mesh.diagnostics["minimum_mmg_quality"] == pytest.approx(
        np.sqrt(432 * det**2 / edges2**3).min(),
    )
    faces = mesh.tetrahedra[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    _, indices, counts = np.unique(
        np.sort(faces, axis=1),
        return_index=True,
        return_counts=True,
        axis=0,
    )
    assert counts.max() == 2

    def oriented(tri):
        return tuple(np.roll(tri, -np.argmin(tri)))

    boundary = faces[indices[counts == 1]]
    assert len(mesh.surface) == len(boundary)
    assert {oriented(tri) for tri in mesh.surface} == {oriented(tri) for tri in boundary}


def _assert_trim_labels(path, mesh, ocp, face_count):
    from tools.cad_reference.exchange import read_solid  # ruff: ignore[import-outside-top-level] - optional OCP.

    _, faces = read_solid(path, allow_cavities=True)
    np.testing.assert_array_equal(np.unique(mesh.boundary_tags), np.arange(1, face_count + 1))
    for tag, face in enumerate(faces, 1):
        selected = mesh.surface[mesh.boundary_tags == tag]
        assert np.all(mesh.constraint_masks[selected] & (1 << (tag - 1)))
        np.testing.assert_array_equal(mesh.surface_for(f"face{tag}"), selected)
        points = mesh.points[selected]
        plane = ocp.BRepAdaptor.BRepAdaptor_Surface(face).Plane()
        for point in points.reshape(-1, 3):
            assert plane.Distance(ocp.gp.gp_Pnt(*point)) < 1e-6
        for point in points.mean(axis=1):
            state = ocp.BRepClass.BRepClass_FaceClassifier(
                face,
                ocp.gp.gp_Pnt(*point),
                1e-6,
            ).State()
            assert state == ocp.TopAbs.TopAbs_IN


@pytest.mark.parametrize("suffix", ["step", "iges"])
@pytest.mark.parametrize(
    ("name", "expected"),
    [("housing", (6624, 7188, 12)), ("stair", (768, 552, 16))],
)
def test_orthogonal_exact_budget(tmp_path, suffix, name, expected):
    ocp = pytest.importorskip("OCP")
    budget, volume, faces = expected
    if name == "housing":
        path = tmp_path / f"housing.{suffix}"
        _write(_housing(ocp), path, ocp)
    else:
        path = GENERALIZATION / "orthogonal-holdout" / f"rotated-stair.{suffix}"
    with pytest.raises(ValueError, match="max_tetrahedra"):
        meshers.generate_cad(path, size=2, method="orthogonal", max_tetrahedra=budget - 1)
    mesh = meshers.generate_cad(path, size=2, method="orthogonal", max_tetrahedra=budget)
    assert len(mesh.tetrahedra) == budget
    _assert_conforming(mesh, volume)
    _assert_trim_labels(path, mesh, ocp, faces)
    if name == "housing":
        cavity_lo, cavity_hi = (4, 3.5, 3), (21, 15.5, 11)
        centroids = mesh.points[mesh.tetrahedra].mean(axis=1)
        assert not np.any(np.all((centroids > cavity_lo) & (centroids < cavity_hi), axis=1))


def test_orthogonal_export(tmp_path):
    ocp = pytest.importorskip("OCP")
    pv = pytest.importorskip("pyvista")
    path = tmp_path / "housing.step"
    _write(_housing(ocp), path, ocp)
    mesh = meshers.generate_cad(path, size=2, method="orthogonal")
    path = tmp_path / "boundary.vtkhdf"
    mesh.write_vtkhdf(path, surface=True)
    reopened = pv.read(path)
    np.testing.assert_array_equal(reopened.points, mesh.points)
    np.testing.assert_array_equal(reopened.cell_connectivity.reshape(-1, 3), mesh.surface)
    np.testing.assert_array_equal(reopened.cell_data["BoundaryTag"], mesh.boundary_tags)


def test_orthogonal_rejects_nonorthogonal_planes(tmp_path):
    ocp = pytest.importorskip("OCP")
    transform = ocp.gp.gp_Trsf()
    transform.SetRotation(ocp.gp.gp_Ax1(ocp.gp.gp_Pnt(6, 5, 4), ocp.gp.gp_Dir(0, 0, 1)), 0.43)
    cutter = _box(ocp, (6, -20, -20), (30, 50, 50))
    tilted = ocp.BRepBuilderAPI.BRepBuilderAPI_Transform(cutter, transform, theCopyGeom=True)
    common = ocp.BRepAlgoAPI.BRepAlgoAPI_Common(
        _box(ocp, (0, 0, 0), (12, 10, 9)),
        tilted.Shape(),
    )
    path = tmp_path / "diagonal.step"
    _write(common.Shape(), path, ocp)
    with pytest.raises(ValueError, match="perpendicular"):
        meshers.generate_cad(path, size=2, method="orthogonal")


def test_orthogonal_preserves_coplanar_trim_tags(tmp_path):
    ocp = pytest.importorskip("OCP")
    joined = ocp.BRepAlgoAPI.BRepAlgoAPI_Fuse(
        _box(ocp, (0, 0, 0), (2, 3, 4)),
        _box(ocp, (2, 0, 0), (3, 3, 4)),
    )
    path = tmp_path / "coplanar.step"
    _write(joined.Shape(), path, ocp)
    mesh = meshers.generate_cad(path, size=1.5, method="orthogonal")
    _assert_trim_labels(path, mesh, ocp, 10)


def test_orthogonal_l_shaped_coplanar_trim(tmp_path):
    ocp = pytest.importorskip("OCP")
    box = _box(ocp, (0, 0, 0), (2, 2, 1))
    corner = _box(ocp, (1, 1, 0), (1, 1, 1))
    remainder = ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(box, corner).Shape()
    joined = ocp.BRepAlgoAPI.BRepAlgoAPI_Fuse(remainder, corner).Shape()
    path = tmp_path / "coplanar-l.step"
    _write(joined, path, ocp)
    mesh = meshers.generate_cad(path, size=3, method="orthogonal")
    _assert_trim_labels(path, mesh, ocp, 10)

    facet_tags = {}
    for (a, b, c), tag in zip(mesh.surface, mesh.boundary_tags, strict=True):
        for u, v in ((a, b), (b, c), (c, a)):
            facet_tags.setdefault(tuple(sorted((u, v))), set()).add(tag)
    expected = sorted(edge for edge, tags in facet_tags.items() if len(tags) > 1)
    np.testing.assert_array_equal(mesh.feature_edges, expected)


def _assembly(ocp, offset):
    compound = ocp.TopoDS.TopoDS_Compound()
    builder = ocp.BRep.BRep_Builder()
    builder.MakeCompound(compound)
    for origin in [(0, 0, 0), offset]:
        builder.Add(compound, _box(ocp, origin, (2, 1, 1)))
    return compound


@pytest.mark.parametrize("suffix", [".step", ".iges"])
def test_assembly(tmp_path, suffix):
    ocp = pytest.importorskip("OCP")
    path = tmp_path / ("pair" + suffix)
    _write(_assembly(ocp, (2, 0, 0)), path, ocp)
    m = meshers.generate_assembly(path, size=0.5)
    xyz = m["points"][m["tetrahedra"]]
    volumes = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
    assert np.all(volumes > 0)
    np.testing.assert_allclose(np.bincount(m["solid_ids"], weights=volumes), [2, 2])
    assert len(m["interfaces"]) == 8
    assert np.all(m["interface_solids"] == [0, 1])
    assert set(m["boundary_tags"]) | set(m["interface_tags"].flat) == set(range(1, 13))
    a, b, c = np.moveaxis(m["points"][m["interfaces"]], 1, 0)
    assert np.all(np.cross(b - a, c - a)[:, 0] > 0)
    faces = m["tetrahedra"][:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
    keys, counts = np.unique(np.sort(faces, axis=1), axis=0, return_counts=True)
    assert np.all(counts <= 2)
    assert set(map(tuple, keys[counts == 1])) == set(map(tuple, np.sort(m["surface"], axis=1)))
    with pytest.raises(ValueError, match="one solid"):
        meshers.generate_cad(path, size=0.5)


def _compound(ocp, shapes):
    compound = ocp.TopoDS.TopoDS_Compound()
    builder = ocp.BRep.BRep_Builder()
    builder.MakeCompound(compound)
    for shape in shapes:
        builder.Add(compound, shape)
    return compound


def _assert_assembly_conforming(m, expected_volumes, expected_interface_area=None, rtol=1e-7):
    xyz = m["points"][m["tetrahedra"]]
    volumes = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
    assert np.all(volumes > 0)
    np.testing.assert_allclose(
        np.bincount(m["solid_ids"], weights=volumes),
        expected_volumes,
        rtol=rtol,
    )
    faces = m["tetrahedra"][:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
    keys, counts = np.unique(np.sort(faces, axis=1), axis=0, return_counts=True)
    assert np.all(counts <= 2)
    assert set(map(tuple, keys[counts == 1])) == set(map(tuple, np.sort(m["surface"], axis=1)))
    if expected_interface_area is not None:
        a, b, c = np.moveaxis(m["points"][m["interfaces"]], 1, 0)
        area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum()
        assert area == pytest.approx(expected_interface_area, rel=rtol)


@pytest.mark.parametrize("suffix", [".step", ".iges"])
def test_assembly_partial_face_contact(tmp_path, suffix):
    ocp = pytest.importorskip("OCP")
    path = tmp_path / ("staggered" + suffix)
    _write(_assembly(ocp, (2, 0.5, 0)), path, ocp)
    m = meshers.generate_assembly(path, size=0.5)
    _assert_assembly_conforming(m, [2.0, 2.0], expected_interface_area=0.5)
    assert np.all(m["interface_solids"] == [0, 1])
    assert set(m["boundary_tags"]) | set(m["interface_tags"].flat) == set(range(1, 13))


def test_assembly_rotated_orthogonal(tmp_path):
    ocp = pytest.importorskip("OCP")
    trsf = ocp.gp.gp_Trsf()
    trsf.SetRotation(
        ocp.gp.gp_Ax1(ocp.gp.gp_Pnt(0, 0, 0), ocp.gp.gp_Dir(1, 2, 3)),
        0.43,
    )
    rotated = ocp.BRepBuilderAPI.BRepBuilderAPI_Transform(
        _assembly(ocp, (2, 0, 0)),
        trsf,
        theCopyGeom=True,
    ).Shape()
    path = tmp_path / "rotated.step"
    _write(rotated, path, ocp)
    m = meshers.generate_assembly(path, size=0.5)
    _assert_assembly_conforming(m, [2.0, 2.0], expected_interface_area=1.0)
    assert len(m["interfaces"]) == 8
    assert np.all(m["interface_solids"] == [0, 1])


def test_assembly_cavity_inclusion(tmp_path):
    ocp = pytest.importorskip("OCP")
    housing = _housing(ocp)
    core = _box(ocp, (4, 3.5, 3), (17, 12, 8))
    path = tmp_path / "cavity_inclusion.step"
    _write(_compound(ocp, [housing, core]), path, ocp)
    m = meshers.generate_assembly(path, size=4.0)
    cavity_area = 2 * (17 * 12 + 17 * 8 + 12 * 8)
    _assert_assembly_conforming(m, [7188.0, 1632.0], expected_interface_area=cavity_area)
    assert np.all(m["interface_solids"] == [0, 1])
    assert set(m["boundary_tags"]) | set(m["interface_tags"].flat) == set(range(1, 19))


def test_assembly_fiber_in_matrix_prism(tmp_path):
    ocp = pytest.importorskip("OCP")
    plate = _box(ocp, (-2, -2, 0), (4, 4, 3))
    fiber = ocp.BRepPrimAPI.BRepPrimAPI_MakeCylinder(
        ocp.gp.gp_Ax2(ocp.gp.gp_Pnt(0, 0, 0), ocp.gp.gp_Dir(0, 0, 1)),
        1.0,
        3.0,
    ).Shape()
    matrix = ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(plate, fiber).Shape()
    path = tmp_path / "fiber_matrix.step"
    _write(_compound(ocp, [matrix, fiber]), path, ocp)
    m = meshers.generate_assembly(path, size=0.8)
    fiber_vol = np.pi * 1.0**2 * 3.0
    matrix_vol = 4.0 * 4.0 * 3.0 - fiber_vol
    cyl_area = 2.0 * np.pi * 1.0 * 3.0
    _assert_assembly_conforming(
        m,
        [matrix_vol, fiber_vol],
        expected_interface_area=cyl_area,
        rtol=0.02,
    )
    assert np.all(m["interface_solids"] == [0, 1])
    assert len(m["interfaces"]) > 0


def test_assembly_stacked_coaxial_cylinders(tmp_path):
    ocp = pytest.importorskip("OCP")
    bottom = ocp.BRepPrimAPI.BRepPrimAPI_MakeCylinder(
        ocp.gp.gp_Ax2(ocp.gp.gp_Pnt(0, 0, 0), ocp.gp.gp_Dir(0, 0, 1)),
        2.0,
        2.0,
    ).Shape()
    top = ocp.BRepPrimAPI.BRepPrimAPI_MakeCylinder(
        ocp.gp.gp_Ax2(ocp.gp.gp_Pnt(0, 0, 2), ocp.gp.gp_Dir(0, 0, 1)),
        1.0,
        2.0,
    ).Shape()
    path = tmp_path / "stacked_cylinders.step"
    _write(_compound(ocp, [bottom, top]), path, ocp)
    m = meshers.generate_assembly(path, size=0.7)
    _assert_assembly_conforming(
        m,
        [np.pi * 4.0 * 2.0, np.pi * 1.0 * 2.0],
        expected_interface_area=np.pi * 1.0**2,
        rtol=0.02,
    )
    assert np.all(m["interface_solids"] == [0, 1])


def test_assembly_rejects_overlaps_and_unsupported(tmp_path):
    ocp = pytest.importorskip("OCP")
    overlap_boxes = tmp_path / "overlap_boxes.step"
    _write(_assembly(ocp, (1, 0, 0)), overlap_boxes, ocp)
    with pytest.raises(ValueError, match="Overlapping"):
        meshers.generate_assembly(overlap_boxes, size=0.5)

    c1 = ocp.BRepPrimAPI.BRepPrimAPI_MakeCylinder(
        ocp.gp.gp_Ax2(ocp.gp.gp_Pnt(0, 0, 0), ocp.gp.gp_Dir(0, 0, 1)),
        1.0,
        2.0,
    ).Shape()
    c2 = ocp.BRepPrimAPI.BRepPrimAPI_MakeCylinder(
        ocp.gp.gp_Ax2(ocp.gp.gp_Pnt(0.5, 0, 0), ocp.gp.gp_Dir(0, 0, 1)),
        1.0,
        2.0,
    ).Shape()
    overlap_cyls = tmp_path / "overlap_cyls.step"
    _write(_compound(ocp, [c1, c2]), overlap_cyls, ocp)
    with pytest.raises(ValueError, match="Overlapping"):
        meshers.generate_assembly(overlap_cyls, size=0.5)

    s1 = ocp.BRepPrimAPI.BRepPrimAPI_MakeSphere(ocp.gp.gp_Pnt(0, 0, 0), 1.0).Shape()
    s2 = ocp.BRepPrimAPI.BRepPrimAPI_MakeSphere(ocp.gp.gp_Pnt(2, 0, 0), 1.0).Shape()
    spheres = tmp_path / "spheres.step"
    _write(_compound(ocp, [s1, s2]), spheres, ocp)
    with pytest.raises(ValueError, match="Unsupported"):
        meshers.generate_assembly(spheres, size=0.5)


@pytest.mark.parametrize(
    ("distance", "tilt", "offset", "error"),
    [
        (1.999, 0.0, 0.0, "Overlapping"),
        (1.999, 0.0, 99.0, "Overlapping"),
        (4.0, 0.0001, 0.0, "parallel sweep axis"),
    ],
)
def test_prism_assembly_rejects_projection_errors(tmp_path, distance, tilt, offset, error):
    ocp = pytest.importorskip("OCP")

    def cylinder(r, slope, z):
        angle = np.pi / 24
        axis = ocp.gp.gp_Ax2(
            ocp.gp.gp_Pnt(r * np.cos(angle), r * np.sin(angle), z),
            ocp.gp.gp_Dir(slope, 0, 1),
        )
        return ocp.BRepPrimAPI.BRepPrimAPI_MakeCylinder(axis, 1.0, 100.0).Shape()

    path = tmp_path / "cylinders.step"
    _write(_compound(ocp, [cylinder(0, 0, 0), cylinder(distance, tilt, offset)]), path, ocp)
    with pytest.raises(ValueError, match=error):
        meshers.generate_assembly(path, size=0.5)
