# Copyright (c) 2026 Kevin Marchais

"""Round-trip CAD fixtures through the STEP and IGES translators."""

import math
from collections import Counter
from importlib import import_module
from pathlib import Path

import meshers
import numpy as np
import pytest

ocp = pytest.importorskip("OCP.OCP")
read_profile = import_module("meshers._cad_profile").read_profile
gp = ocp.gp
primitives = ocp.BRepPrimAPI
builders = ocp.BRepBuilderAPI


def _write(shape, path):
    if path.suffix == ".iges":
        # Mode 0 writes the independent trimmed faces used by many IGES exporters.
        writer = ocp.IGESControl.IGESControl_Writer("INCH", 0)
        assert writer.AddShape(shape)
        assert writer.Write(str(path))
    else:
        writer = ocp.STEPControl.STEPControl_Writer()
        assert (
            writer.Transfer(shape, ocp.STEPControl.STEPControl_AsIs)
            == ocp.IFSelect.IFSelect_RetDone
        )
        assert writer.Write(str(path)) == ocp.IFSelect.IFSelect_RetDone


def _faces_in_file(path):
    if path.suffix == ".iges":
        reader = ocp.IGESControl.IGESControl_Reader()
    else:
        reader = ocp.STEPControl.STEPControl_Reader()
    assert reader.ReadFile(str(path)) == ocp.IFSelect.IFSelect_RetDone
    assert reader.TransferRoots() > 0
    faces = ocp.TopTools.TopTools_IndexedMapOfShape()
    ocp.TopExp.TopExp.MapShapes_s(reader.OneShape(), ocp.TopAbs.TopAbs_FACE, faces)
    return list(faces)


def _distance(coords, shape):
    vertex = builders.BRepBuilderAPI_MakeVertex(gp.gp_Pnt(*coords)).Vertex()
    return ocp.BRepExtrema.BRepExtrema_DistShapeShape(vertex, shape).Value()


def _box():
    return primitives.BRepPrimAPI_MakeBox(10.0, 12.0, 4.0).Shape()


def _drill(z, depth):
    axis = gp.gp_Ax2(gp.gp_Pnt(4, 4, z), gp.gp_Dir(0, 0, 1))
    bore = primitives.BRepPrimAPI_MakeCylinder(axis, 2.0, depth).Shape()
    return ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(_box(), bore).Shape()


def _compound(one, other):
    result = ocp.TopoDS.TopoDS_Compound()
    builder = ocp.BRep.BRep_Builder()
    builder.MakeCompound(result)
    for shape in (one, other):
        builder.Add(result, shape)
    return result


def _check_quadratic_nodes(path, faces):
    quadratic = meshers.generate_cad(path, size=1.3, order=2)
    for tag in range(1, len(faces) + 1):
        ids = np.unique(quadratic.surface[quadratic.boundary_tags == tag])
        assert len(ids) > 0
        for point in quadratic.points[ids]:
            face = ocp.TopoDS.TopoDS.Face_s(faces[tag - 1])
            if _distance(point, face) < 1e-5:
                continue
            # Extrema can return the distance to a rim for a point on an IGES
            # surface of revolution. Check its support and trimming wires separately.
            p = gp.gp_Pnt(*point)
            cylinder = gp.gp_Cylinder()
            assert ocp.ShapeAnalysis.ShapeAnalysis_CanonicalRecognition(face).IsCylinder(
                1e-5,
                cylinder,
            )
            assert abs(gp.gp_Lin(cylinder.Axis()).Distance(p) - cylinder.Radius()) < 1e-5
            state = ocp.BRepClass.BRepClass_FaceClassifier(face, p, 1e-5).State()
            assert state in {ocp.TopAbs.TopAbs_IN, ocp.TopAbs.TopAbs_ON}

    return quadratic


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_rotated_three_bore_ligaments(tmp_path, ext):
    centers = np.array([[3.0, 3.0], [6.25, 3.8], [5.65, 6.8]])
    radii = [1.65, 1.4, 1.45]
    solid = primitives.BRepPrimAPI_MakeBox(10.0, 10.0, 3.0).Shape()
    for (x, y), radius in zip(centers, radii, strict=True):
        bore = gp.gp_Ax2(gp.gp_Pnt(x, y, -1), gp.gp_Dir(0, 0, 1))
        cutter = primitives.BRepPrimAPI_MakeCylinder(bore, radius, 5.0).Shape()
        solid = ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(solid, cutter).Shape()
    transform = gp.gp_Trsf()
    transform.SetRotation(gp.gp_Ax1(gp.gp_Pnt(), gp.gp_Dir(1, -2, 3)), 0.63)
    transform.SetTranslationPart(gp.gp_Vec(14, -18, 123))
    path = tmp_path / ("three-bores" + ext)
    _write(builders.BRepBuilderAPI_Transform(solid, transform, theCopyGeom=True).Shape(), path)
    options = {"method": "lattice-prism", "size": 1.2, "chord_tolerance": 0.015, "rim_growth": 0.5}
    mesh = meshers.generate_cad(path, **options)
    _check_tet4_faces(mesh)
    for i, j in [(0, 1), (1, 2)]:
        direction = centers[j] - centers[i]
        direction /= np.linalg.norm(direction)
        for rim in (centers[i] + radii[i] * direction, centers[j] - radii[j] * direction):
            for z in [0.0, 3.0]:
                point = gp.gp_Pnt(*rim, z).Transformed(transform)
                assert np.linalg.norm(mesh.points - point.Coord(), axis=1).min() < 1e-5


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_rotated_through_hole_units_spacing_and_original_face_tags(tmp_path, ext):
    rotation = gp.gp_Trsf()
    rotation.SetRotation(gp.gp_Ax1(gp.gp_Pnt(1, 2, 3), gp.gp_Dir(1, 2, 3)), 0.63)
    rotation.SetTranslationPart(gp.gp_Vec(14, -18, 123))
    shape = builders.BRepBuilderAPI_Transform(_drill(-1, 6), rotation, theCopyGeom=True).Shape()
    path = tmp_path / ("prism" + ext)
    _write(shape, path)
    origin, u, v, sweep, xy, segments, tags, caps = read_profile(path, 1.3, 10_000)
    assert np.linalg.norm(sweep) == pytest.approx(4.0, abs=1e-6)
    np.testing.assert_allclose(np.cross(u, v), np.asarray(sweep) / 4.0, atol=1e-6)
    np.testing.assert_allclose(np.array([u, v]) @ np.array([u, v]).T, np.eye(2), atol=1e-10)
    assert len(set(map(tuple, xy))) == len(xy)
    assert set(Counter(i for edge in segments for i in edge).values()) == {2}
    world = np.asarray(origin) + np.asarray(xy) @ np.asarray([u, v])
    lengths = np.linalg.norm(np.diff(world[segments], axis=1), axis=2).ravel()
    assert 0.0 < lengths.min() <= lengths.max() <= 1.3 + 1e-6

    faces = _faces_in_file(path)
    assert len(faces) == 7
    assert set(tags) | set(caps) == set(range(1, 8))
    # Check each segment's endpoints at mid-height against its actual imported face.
    for (a, b), tag in zip(segments, tags, strict=True):
        for point in world[[a, b]]:
            assert _distance(point + np.asarray(sweep) * 0.5, faces[tag - 1]) < 1e-5
        assert _distance(world[a], faces[caps[0] - 1]) < 1e-5
        assert _distance(world[b] + sweep, faces[caps[1] - 1]) < 1e-5

    _check_quadratic_nodes(path, faces)

    # The rectangular perimeter and circular bore have independent known lengths in mm.
    perimeters = sorted(sum(lengths[np.asarray(tags) == tag]) for tag in set(tags))
    assert perimeters == pytest.approx([10, 10, 12, 12, 4 * math.pi], rel=0.004)


def test_coarse_major_circular_arc_uses_angular_sampling(tmp_path):
    path = tmp_path / "sector.stp"
    _write(primitives.BRepPrimAPI_MakeCylinder(2.0, 3.0, 1.5 * math.pi).Shape(), path)
    _, _, _, _, xy, segments, tags, _ = read_profile(path, 1000, 1000)
    assert sorted(Counter(tags).values())[:2] == [1, 1]
    assert max(Counter(tags).values()) >= 18
    _check_quadratic_nodes(path, _faces_in_file(path))
    lengths = np.linalg.norm(np.diff(np.asarray(xy)[segments], axis=1), axis=2)
    assert lengths.sum() == pytest.approx(4 + 3 * math.pi, rel=0.003)


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_rotated_quadratic_edge_notch(tmp_path, ext):
    axis = gp.gp_Ax2(gp.gp_Pnt(4, 0, -1), gp.gp_Dir(0, 0, 1))
    cutter = primitives.BRepPrimAPI_MakeCylinder(axis, 2.0, 6.0).Shape()
    notch = ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(_box(), cutter).Shape()
    rotation = gp.gp_Trsf()
    rotation.SetRotation(gp.gp_Ax1(gp.gp_Pnt(1, 2, 3), gp.gp_Dir(1, 2, 3)), 0.63)
    path = tmp_path / ("notch" + ext)
    _write(builders.BRepBuilderAPI_Transform(notch, rotation, theCopyGeom=True).Shape(), path)
    faces = _faces_in_file(path)
    assert len(faces) == 8
    mesh = _check_quadratic_nodes(path, faces)
    caps = read_profile(path, 1.3, 10_000)[-1]
    wall_edges = {}
    seams = 0
    for tri, tag in zip(mesh.surface, mesh.boundary_tags, strict=True):
        if tag in caps:
            continue
        for a, b, mid in ((0, 1, 3), (1, 2, 4), (2, 0, 5)):
            edge = tuple(sorted((tri[a], tri[b])))
            prior = wall_edges.setdefault(edge, (tag, tri[mid]))
            if prior[0] != tag:
                assert prior[1] == tri[mid]
                midpoint = mesh.points[list(edge)].mean(0)
                np.testing.assert_array_equal(mesh.points[tri[mid]], midpoint)
                seams += 1
    # Six profile corners swept through ceil(4 / 1.3) layers.
    assert seams == 24


def _split_wall():
    # Keep the seam halfway up the cylinder.
    upper = primitives.BRepPrimAPI_MakeCylinder(
        gp.gp_Ax2(gp.gp_Pnt(0, 0, 2), gp.gp_Dir(0, 0, 1)),
        4.0,
        2.0,
    ).Shape()
    lower = primitives.BRepPrimAPI_MakeCylinder(4.0, 2.0).Shape()
    return ocp.BRepAlgoAPI.BRepAlgoAPI_Fuse(lower, upper).Shape()


def _extrude(polygon, direction):
    wire = builders.BRepBuilderAPI_MakePolygon()
    for x, y in polygon:
        wire.Add(gp.gp_Pnt(x, y, 0))
    wire.Close()
    face = builders.BRepBuilderAPI_MakeFace(wire.Wire()).Face()
    return primitives.BRepPrimAPI_MakePrism(face, gp.gp_Vec(*direction)).Shape()


_SKEW_CAP = [(0, 0), (7, 0), (7, 2.4), (3.1, 2.4), (3.1, 5.8), (0, 5.8)]
_SKEW_SWEEP = (2.4, -1.7, 3.8)


def _skew_prism(*, rotated):
    shape = _extrude(_SKEW_CAP, _SKEW_SWEEP)
    if rotated:
        rotation = gp.gp_Trsf()
        rotation.SetRotation(gp.gp_Ax1(gp.gp_Pnt(), gp.gp_Dir(1, -2, 3)), 0.71)
        rotation.SetTranslationPart(gp.gp_Vec(14, -18, 123))
        shape = builders.BRepBuilderAPI_Transform(shape, rotation, theCopyGeom=True).Shape()
    return shape


@pytest.mark.parametrize("ext", [".step", ".iges"])
@pytest.mark.parametrize("rotated", [False, True])
@pytest.mark.parametrize("method", ["prism", "graded-prism", "lattice-prism"])
def test_oblique_concave_prism(tmp_path, ext, rotated, method):
    path = tmp_path / ("skew" + ext)
    _write(_skew_prism(rotated=rotated), path)
    options = {"method": method, "size": 1.15}
    mesh = meshers.generate_cad(path, **options)

    p = mesh.points[mesh.tetrahedra]
    signed = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    expected_volume = (7 * 2.4 + 3.1 * (5.8 - 2.4)) * 3.8
    assert signed.min() > 0
    assert signed.sum() == pytest.approx(expected_volume, rel=1e-8)
    assert mesh.diagnostics["volume"] == pytest.approx(signed.sum())
    intervals = "layers" if method == "prism" else "minimum_axial_intervals"
    assert mesh.diagnostics[intervals] == math.ceil(np.linalg.norm(_SKEW_SWEEP) / options["size"])
    _check_tet4_faces(mesh)

    faces = _faces_in_file(path)
    assert len(faces) == 8
    assert set(mesh.boundary_tags) == set(range(1, len(faces) + 1))
    for tag, face in enumerate(faces, start=1):
        triangles = mesh.surface[mesh.boundary_tags == tag]
        samples = np.vstack((mesh.points[np.unique(triangles)], mesh.points[triangles].mean(1)))
        assert max(_distance(point, face) for point in samples) < 1e-5

    count = len(mesh.tetrahedra)
    exact = meshers.generate_cad(path, max_tetrahedra=count, **options)
    np.testing.assert_array_equal(exact.tetrahedra, mesh.tetrahedra)
    with pytest.raises((meshers.MeshingError, ValueError), match=r"budget|max_tetrahedra"):
        meshers.generate_cad(path, max_tetrahedra=count - 1, **options)


@pytest.mark.parametrize("method", ["prism", "graded-prism"])
def test_oblique_prism_quadratic_midpoints(tmp_path, method):
    path = tmp_path / "skew.iges"
    _write(_skew_prism(rotated=True), path)
    linear = meshers.generate_cad(path, method=method, size=1.15)
    mesh = meshers.generate_cad(path, method=method, size=1.15, order=2)
    np.testing.assert_array_equal(mesh.tetrahedra[:, :4], linear.tetrahedra)
    np.testing.assert_array_equal(mesh.boundary_tags, linear.boundary_tags)
    ends = mesh.points[mesh.surface[:, :3]]
    np.testing.assert_allclose(
        mesh.points[mesh.surface[:, 3:]],
        (ends + np.roll(ends, -1, axis=1)) / 2,
    )
    assert mesh.diagnostics["minimum_jacobian_ratio"] == pytest.approx(1)


def test_rejects_oblique_circular_extrusion(tmp_path):
    circle = gp.gp_Circ(gp.gp_Ax2(), 2.0)
    edge = builders.BRepBuilderAPI_MakeEdge(circle).Edge()
    face = builders.BRepBuilderAPI_MakeFace(builders.BRepBuilderAPI_MakeWire(edge).Wire()).Face()
    solid = primitives.BRepPrimAPI_MakePrism(face, gp.gp_Vec(*_SKEW_SWEEP)).Shape()
    path = tmp_path / "skew-circle.step"
    _write(solid, path)
    with pytest.raises(ValueError, match="planar or cylindrical walls"):
        meshers.generate_cad(path, size=1)


@pytest.mark.parametrize(
    ("make_shape", "message"),
    [
        (lambda: _drill(2, 4), "matching caps"),
        (lambda: _drill(1, 2), "internal cavities"),
        (_split_wall, "matching caps"),
        (lambda: _extrude([(0, 0), (1, 0), (2, 0), (2, 3), (0, 3)], (0, 0, 4)), "matching caps"),
        (lambda: _extrude([(0, 0), (1, 0), (2, 0), (2, 3), (0, 3)], _SKEW_SWEEP), "matching caps"),
        (lambda: primitives.BRepPrimAPI_MakeCone(4, 3, 5).Shape(), "cylindrical walls"),
        (
            lambda: _compound(
                _box(),
                primitives.BRepPrimAPI_MakeBox(gp.gp_Pnt(20, 0, 0), 2, 2, 2).Shape(),
            ),
            "one solid",
        ),
        (
            lambda: _compound(
                _box(),
                builders.BRepBuilderAPI_MakeEdge(gp.gp_Pnt(0, 0, 8), gp.gp_Pnt(2, 0, 8)).Shape(),
            ),
            "one solid",
        ),
        (lambda: primitives.BRepPrimAPI_MakeBox(2, 3, 4).TopFace(), "watertight"),
    ],
    ids=[
        "blind-hole",
        "enclosed-cavity",
        "split-wall",
        "vertical-wall-split",
        "slanted-wall-split",
        "cone",
        "two-bodies",
        "loose-edge",
        "open-face",
    ],
)
def test_rejects_nonprisms_and_loose_geometry(tmp_path, make_shape, message):
    path = tmp_path / "unsupported.step"
    _write(make_shape(), path)
    with pytest.raises(ValueError, match=message):
        read_profile(path, 2, 1000)


def test_rejects_unaffordable_sampling_before_allocating(tmp_path):
    path = tmp_path / "box.step"
    _write(_box(), path)
    with pytest.raises(ValueError, match="budget"):
        read_profile(path, 1e-320, 1000)


def test_round_tripped_nurbs_tube(tmp_path):
    tube = Path(__file__).resolve().parents[3] / "benchmarks/cad/fixtures/tube.step"
    solid, _ = import_module("meshers._cad_import").read_solid(tube)
    path = tmp_path / "nurbs.step"
    _write(builders.BRepBuilderAPI_NurbsConvert(solid, Copy=True).Shape(), path)
    mesh = meshers.generate_cad(path, size=0.8, method="annular")
    assert set(mesh.boundary_tags) == {1, 2, 3, 4}
    assert mesh.diagnostics["volume"] == pytest.approx(64 * math.pi, rel=0.005)


@pytest.mark.parametrize("method", ["annular", "annular-hex8"])
@pytest.mark.parametrize("offset_mm", [0.0, 1e-6, 0.18])
def test_annulus_keeps_rotated_offset_seams(tmp_path, offset_mm, method):
    import meshers  # ruff: ignore[import-outside-top-level] - exercise the complete adapter here.

    center = gp.gp_Pnt(-19, 27, -16)
    direction = gp.gp_Dir(-2, 3, 7)
    outer_axis = gp.gp_Ax2(center, direction)
    inner_axis = gp.gp_Ax2(
        center,
        direction,
        outer_axis.XDirection().Rotated(gp.gp_Ax1(center, direction), 0.717),
    )
    if offset_mm:
        inner_axis.Translate(gp.gp_Vec(outer_axis.XDirection()) * offset_mm)
    outer = primitives.BRepPrimAPI_MakeCylinder(outer_axis, 3.8, 2.7).Shape()
    inner = primitives.BRepPrimAPI_MakeCylinder(inner_axis, 2.1, 2.7).Shape()
    path = tmp_path / "rotated-tube.step"
    _write(ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(outer, inner).Shape(), path)
    if offset_mm:
        with pytest.raises(ValueError, match="concentric"):
            meshers.generate_cad(path, size=0.55, method=method)
        return
    mesh = meshers.generate_cad(path, size=0.55, method=method)
    assert mesh.diagnostics["volume"] == pytest.approx(math.pi * (3.8**2 - 2.1**2) * 2.7, rel=0.004)
    if method == "annular-hex8":
        assert mesh.diagnostics["minimum_jacobian_bound"] > 0
        faces = _faces_in_file(path)
        for tag in range(1, 5):
            nodes = np.unique(mesh.surface[mesh.boundary_tags == tag])
            assert len(nodes) > 0
            assert np.all(mesh.constraint_masks[nodes] & (1 << (tag - 1)))
            assert max(_distance(p, faces[tag - 1]) for p in mesh.points[nodes]) < 1e-8
        budget = len(mesh.hexahedra)
        exact = meshers.generate_cad(path, size=0.55, method=method, max_tetrahedra=budget)
        assert len(exact.hexahedra) == budget
        with pytest.raises(ValueError, match="budget"):
            meshers.generate_cad(path, size=0.55, method=method, max_tetrahedra=budget - 1)
        with pytest.raises(ValueError, match="requires order=1"):
            meshers.generate_cad(path, size=0.55, method=method, order=2)
    for axis, radius in ((outer_axis, 3.8), (inner_axis, 2.1)):
        rim = center.Translated(gp.gp_Vec(axis.XDirection()) * radius)
        for p in (rim, rim.Translated(gp.gp_Vec(direction) * 2.7)):
            assert np.min(np.linalg.norm(mesh.points - p.Coord(), axis=1)) < 1e-8


def _clipped_block(offset):
    # Intersect a 6 mm cube with x+y+z <= offset.
    box = primitives.BRepPrimAPI_MakeBox(6.0, 6.0, 6.0).Shape()
    plane = gp.gp_Pln(gp.gp_Pnt(offset, 0, 0), gp.gp_Dir(1, 1, 1))
    face = builders.BRepBuilderAPI_MakeFace(plane).Face()
    halfspace = primitives.BRepPrimAPI_MakeHalfSpace(face, gp.gp_Pnt(0, 0, 0)).Solid()
    return ocp.BRepAlgoAPI.BRepAlgoAPI_Common(box, halfspace).Shape()


def _frustum():
    frame = gp.gp_Ax2(gp.gp_Pnt(14, -18, 123), gp.gp_Dir(1, 2, 3))
    return primitives.BRepPrimAPI_MakeWedge(frame, 6, 4, 8, 1, 1, 4, 5).Shape()


@pytest.mark.parametrize("ext", [".step", ".iges"])
@pytest.mark.parametrize(
    ("make_shape", "volume"),
    [(lambda: _clipped_block(6), 36), (lambda: _clipped_block(16), 216 - 8 / 6), (_frustum, 112)],
    ids=["tetrahedron", "bevelled-block", "rotated-frustum"],
)
def test_polyhedral_solid(tmp_path, make_shape, volume, ext):
    path = tmp_path / ("nonprism" + ext)
    _write(make_shape(), path)
    with pytest.raises(ValueError, match="matching caps"):
        meshers.generate_cad(path, size=1.5)
    mesh = meshers.generate_cad(path, size=1.5, method="polyhedral")
    assert mesh.diagnostics["backend"] == "cad-polyhedral"
    p = mesh.points[mesh.tetrahedra]
    signed = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    assert signed.min() > 0
    assert signed.sum() == pytest.approx(volume, rel=1e-7)
    assert mesh.diagnostics["volume"] == pytest.approx(signed.sum())
    _check_tet4_faces(mesh)


def _check_tet4_faces(mesh):
    faces = mesh.tetrahedra[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    keys, inverse, counts = np.unique(
        np.sort(faces, axis=1),
        return_inverse=True,
        return_counts=True,
        axis=0,
    )
    a, b, c = faces.T
    signs = np.where((a > b) ^ (a > c) ^ (b > c), -1, 1)
    assert counts.max() == 2
    winding = np.bincount(inverse.ravel(), weights=signs)
    assert np.all(winding[counts == 2] == 0)
    exterior, indices = np.unique(np.sort(mesh.surface, axis=1), axis=0, return_index=True)
    a, b, c = mesh.surface[indices].T
    skin_signs = np.where((a > b) ^ (a > c) ^ (b > c), -1, 1)
    np.testing.assert_array_equal(skin_signs, winding[counts == 1])
    assert len(exterior) == len(mesh.surface)
    np.testing.assert_array_equal(exterior, keys[counts == 1])
    assert len(np.unique(mesh.points, axis=0)) == len(mesh.points)


def test_mapped_frustum_quality_and_budget(tmp_path):
    path = tmp_path / "frustum.step"
    _write(_frustum(), path)
    mesh = meshers.generate_cad(path, size=0.811873, method="mapped")
    assert len(mesh.tetrahedra) < 2000
    p = mesh.points[mesh.tetrahedra]
    signed = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    edges2 = sum(np.sum((p[:, a] - p[:, b]) ** 2, axis=1) for a in range(4) for b in range(a))
    quality = 72 * np.sqrt(3) * signed / edges2**1.5
    assert np.percentile(quality, 5) > 0.5
    assert quality.min() == pytest.approx(mesh.diagnostics["minimum_mmg_quality"])
    assert signed.min() > 0
    assert signed.sum() == pytest.approx(112)
    with pytest.raises(ValueError, match="budget"):
        meshers.generate_cad(path, size=0.811873, method="mapped", max_tetrahedra=1000)


@pytest.mark.parametrize("ext", [".step", ".iges"])
@pytest.mark.parametrize(
    ("method", "order"),
    [("polyhedral", 1), ("polyhedral", 2), ("mapped", 1), ("mapped", 2), ("mapped-hex8", 1)],
)
def test_polyhedral_export_retains_trimmed_occ_faces(tmp_path, ext, method, order):
    pv = pytest.importorskip("pyvista")
    path = tmp_path / ("frustum" + ext)
    _write(_frustum(), path)
    mesh = meshers.generate_cad(path, size=1.5, method=method, order=order)
    exported = tmp_path / "surface.vtkhdf"
    mesh.write_vtkhdf(exported, surface=True)
    skin = pv.read(exported)
    tags = skin.cell_data["BoundaryTag"]
    np.testing.assert_array_equal(tags, mesh.boundary_tags)
    np.testing.assert_array_equal(skin.cell_connectivity.reshape(len(tags), -1), mesh.surface)
    np.testing.assert_array_equal(skin.point_data["SurfaceConstraints"], mesh.constraint_masks)
    for tag in np.unique(tags):
        nodes = mesh.surface[tags == tag]
        assert np.all(mesh.constraint_masks[nodes] & (1 << (int(tag) - 1)))
    faces = _faces_in_file(path)
    np.testing.assert_array_equal(np.unique(tags), np.arange(1, len(faces) + 1))
    for tag, face in enumerate(faces, 1):
        patch = skin.extract_cells(np.flatnonzero(tags == tag))
        assert max(_distance(p, face) for p in patch.points) < 1e-5
        props = ocp.GProp.GProp_GProps()
        ocp.BRepGProp.BRepGProp.SurfaceProperties_s(face, props)
        assert patch.compute_cell_sizes().cell_data["Area"].sum() == pytest.approx(props.Mass())
        # Reverse direction: the original polygon corners and its centre must lie on this patch.
        vertices = ocp.TopTools.TopTools_IndexedMapOfShape()
        ocp.TopExp.TopExp.MapShapes_s(face, ocp.TopAbs.TopAbs_VERTEX, vertices)
        corners = [
            ocp.BRep.BRep_Tool.Pnt_s(ocp.TopoDS.TopoDS.Vertex_s(v)).Coord() for v in vertices
        ]
        probes = np.array([*corners, props.CentreOfMass().Coord()])
        _, closest = patch.find_closest_cell(probes, return_closest_point=True)
        assert np.linalg.norm(probes - closest, axis=1).max() < 1e-5


@pytest.mark.parametrize(
    ("make_shape", "message"),
    [
        (lambda: primitives.BRepPrimAPI_MakeCylinder(2.0, 3.0).Shape(), "straight edges"),
        (lambda: _extrude([(0, 0), (3, 0), (1, 1), (0, 3)], (0, 0, 2)), "convex"),
        (lambda: _extrude([(0, 0), (1, 0), (2, 0), (2, 3), (0, 3)], (0, 0, 2)), "ambiguous"),
        (lambda: _compound(_box(), _frustum()), "one solid"),
    ],
    ids=["curved", "concave", "coplanar-split", "two-bodies"],
)
def test_polyhedral_rejection(tmp_path, make_shape, message):
    path = tmp_path / "unsupported.step"
    _write(make_shape(), path)
    with pytest.raises(ValueError, match=message):
        meshers.generate_cad(path, size=2, method="polyhedral")


@pytest.mark.parametrize("size", [1e-320, 1.0])
def test_polyhedral_budget_precedes_clipping(tmp_path, monkeypatch, size):
    path = tmp_path / "tetra.step"
    _write(_clipped_block(6), path)
    monkeypatch.setattr("meshers._cad_polyhedral.generate_intersection", pytest.fail)
    with pytest.raises(ValueError, match="budget"):
        meshers.generate_cad(path, size=size, method="polyhedral", max_tetrahedra=500)


def test_polyhedral_face_budget(tmp_path):
    angles = np.arange(meshers.MAX_CONSTRAINTS) * math.tau / meshers.MAX_CONSTRAINTS
    path = tmp_path / "many-faces.step"
    _write(_extrude(zip(np.cos(angles), np.sin(angles), strict=True), (0, 0, 2)), path)
    with pytest.raises(ValueError, match="at most"):
        meshers.generate_cad(path, size=1, method="polyhedral")


@pytest.mark.parametrize("order", [1, 2])
def test_graded_prism_notch_quality_and_exact_budget(order):
    path = Path(__file__).resolve().parents[3] / "benchmarks/cad/fixtures/rotated-notch.iges"
    options = {"size": 2.0, "method": "graded-prism", "chord_tolerance": 0.06, "order": order}
    mesh = meshers.generate_cad(path, **options)
    corners = mesh.points[mesh.surface[:, :3]]
    edges = np.roll(corners, -1, axis=1) - corners
    areas = np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1) / 2
    quality = 4 * np.sqrt(3) * areas / (edges**2).sum(axis=(1, 2))
    assert quality.min() > 0.75
    assert np.quantile(quality, 0.05) > 0.84
    assert np.median(quality) > 0.95
    assert mesh.diagnostics["minimum_axial_intervals"] == 2
    np.testing.assert_array_equal(np.unique(mesh.boundary_tags), np.arange(1, 9))

    count = len(mesh.tetrahedra)
    exact = meshers.generate_cad(path, max_tetrahedra=count, **options)
    np.testing.assert_array_equal(exact.points, mesh.points)
    np.testing.assert_array_equal(exact.tetrahedra, mesh.tetrahedra)
    with pytest.raises(meshers.MeshingError, match="max_tetrahedra"):
        meshers.generate_cad(path, max_tetrahedra=count - 1, **options)


def test_lattice_prism_tet4_quality_and_budget():
    path = Path(__file__).resolve().parents[3] / "benchmarks/cad/fixtures/rotated-notch.iges"
    options = {"method": "lattice-prism", "size": 0.39, "chord_tolerance": 0.0045}
    mesh = meshers.generate_cad(path, **options)
    assert mesh.diagnostics["backend"] == "cad-lattice-prism"
    assert mesh.tetrahedra.shape[1] == 4
    np.testing.assert_array_equal(np.unique(mesh.boundary_tags), np.arange(1, 9))
    np.testing.assert_array_equal(np.unique(mesh.tetrahedra), np.arange(len(mesh.points)))
    _check_tet4_faces(mesh)

    p = mesh.points[mesh.tetrahedra]
    det = np.linalg.det(p[:, 1:] - p[:, :1])
    edges2 = sum(np.sum((p[:, a] - p[:, b]) ** 2, axis=1) for a in range(4) for b in range(a))
    quality = 12 * np.sqrt(3) * det / edges2**1.5
    assert quality.min() == pytest.approx(mesh.diagnostics["minimum_mmg_quality"])
    assert quality.min() > 0
    assert np.quantile(quality, 0.05) > 0.72
    corners = mesh.points[mesh.surface]
    edges = np.roll(corners, -1, axis=1) - corners
    twice_area = np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)
    triangle = 2 * np.sqrt(3) * twice_area / (edges**2).sum(axis=(1, 2))
    assert np.quantile(triangle, 0.05) > 0.94

    count = len(p)
    exact = meshers.generate_cad(path, max_tetrahedra=count, **options)
    np.testing.assert_array_equal(exact.tetrahedra, mesh.tetrahedra)
    with pytest.raises(meshers.MeshingError, match="max_tetrahedra"):
        meshers.generate_cad(path, max_tetrahedra=count - 1, **options)
    with pytest.raises(ValueError, match="lattice-prism requires order=1"):
        meshers.generate_cad(path, order=2, **options)


def test_rim_growth_refines_material_near_a_bore_and_respects_budget():
    path = Path(__file__).resolve().parents[3] / "benchmarks/cad/fixtures/plate.step"
    options = {"size": 0.8, "method": "lattice-prism", "chord_tolerance": 0.003}
    base = meshers.generate_cad(path, **options)
    graded = meshers.generate_cad(path, **options, rim_growth=0.2)

    def near_and_far_area(mesh):
        skin = mesh.points[mesh.surface]
        cap = skin[np.all(np.abs(skin[:, :, 2]) < 1e-7, axis=1)]
        radius = np.linalg.norm(cap.mean(axis=1)[:, :2] - [4, 3], axis=1)
        area = np.linalg.norm(np.cross(cap[:, 1] - cap[:, 0], cap[:, 2] - cap[:, 0]), axis=1) / 2
        return np.mean(area[radius < 2.2]), np.mean(area[radius > 5.5])

    near, far = near_and_far_area(base)
    refined_near, refined_far = near_and_far_area(graded)
    assert refined_near < 0.75 * near
    assert refined_far == pytest.approx(far, rel=0.15)
    np.testing.assert_array_equal(np.unique(graded.boundary_tags), np.unique(base.boundary_tags))
    _check_tet4_faces(graded)
    assert graded.diagnostics["minimum_mmg_quality"] > 0
    count = len(graded.tetrahedra)
    exact = meshers.generate_cad(path, **options, rim_growth=0.2, max_tetrahedra=count)
    np.testing.assert_array_equal(exact.points, graded.points)
    np.testing.assert_array_equal(exact.tetrahedra, graded.tetrahedra)
    with pytest.raises(meshers.MeshingError, match="max_tetrahedra"):
        meshers.generate_cad(path, **options, rim_growth=0.2, max_tetrahedra=count - 1)


def test_nearly_constant_rim_spacing_stays_ordered():
    length, spacing = 2.981740348367764, 0.03295621231654795
    edge = builders.BRepBuilderAPI_MakeEdge(gp.gp_Pnt(0, 0, 0), gp.gp_Pnt(length, 0, 0)).Edge()
    curve = ocp.BRepAdaptor.BRepAdaptor_Curve(edge)
    sample = import_module("meshers._cad_profile")._graded_points  # ruff: ignore[private-member-access] - exercise the arc-length inversion at roundoff.
    interior = sample(curve, length, 1, (spacing, 1), 200, growth=4.976756458628367e-18)
    distances = np.diff([0, *(p.X() for p in interior), length])
    np.testing.assert_allclose(distances, length / math.ceil(length / spacing), atol=1e-12)


def test_rim_growth_on_planar_walls_and_invalid_inputs():
    path = Path(__file__).resolve().parents[3] / "benchmarks/cad/fixtures/box.iges"
    base = meshers.generate_cad(path, size=1, method="lattice-prism")
    graded = meshers.generate_cad(path, size=1, method="lattice-prism", rim_growth=0.2)
    for name in ("points", "tetrahedra", "surface", "boundary_tags"):
        np.testing.assert_array_equal(getattr(base, name), getattr(graded, name))
    with pytest.raises(ValueError, match="requires method"):
        meshers.generate_cad(path, size=1, rim_growth=0.2)
    for growth in (0, -0.5, True, np.inf, np.nan):
        with pytest.raises(ValueError, match="finite and positive"):
            meshers.generate_cad(path, size=1, method="lattice-prism", rim_growth=growth)


@pytest.mark.parametrize(
    ("order", "method"),
    [(1, "prism"), (2, "prism"), (1, "graded-prism"), (2, "graded-prism"), (1, "lattice-prism")],
)
def test_two_bores_follow_one_absolute_chord_tolerance(tmp_path, order, method):
    import meshers  # ruff: ignore[import-outside-top-level] - import the package with the optional CAD reader.

    plate = primitives.BRepPrimAPI_MakeBox(16.0, 10.0, 2.0).Shape()
    holes = ((3.0, 3.0, 0.8), (10.0, 6.0, 2.5))
    for x, y, radius in holes:
        axis = gp.gp_Ax2(gp.gp_Pnt(x, y, 0), gp.gp_Dir(0, 0, 1))
        cutter = primitives.BRepPrimAPI_MakeCylinder(axis, radius, 2.0).Shape()
        plate = ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(plate, cutter).Shape()
    path = tmp_path / "two-bores.step"
    _write(plate, path)
    mesh = meshers.generate_cad(path, size=1.2, chord_tolerance=0.035, order=order, method=method)
    faces = _faces_in_file(path)
    assert len(set(mesh.boundary_tags)) == len(faces) == 8
    for x, y, radius in holes:
        # Identify this wall independently by its returned corner radii and measure the chord sag.
        t = mesh.points[mesh.surface]
        radial = np.linalg.norm(t[:, :, :2] - [x, y], axis=2)
        wall = np.max(abs(radial - radius), axis=1) < 1e-8
        assert np.any(wall)
        assert len(np.unique(mesh.boundary_tags[wall])) == 1
        if order == 2:
            assert mesh.diagnostics["minimum_jacobian_ratio"] > 0
            np.testing.assert_allclose(radial[wall], radius, atol=1e-8)
        corners = t[wall, :3]
        mid = (corners + np.roll(corners, 1, axis=1)) * 0.5
        assert np.max(radius - np.linalg.norm(mid[:, :, :2] - [x, y], axis=2)) <= 0.035 + 1e-8


def test_mapped_hex8_budget_labels_and_rejections(tmp_path):
    path = tmp_path / "frustum.step"
    _write(_frustum(), path)
    mesh = meshers.generate_cad(path, method="mapped-hex8", size=100, max_tetrahedra=1)
    assert isinstance(mesh, meshers.HexMesh)
    assert mesh.hexahedra.shape == (1, 8)
    assert mesh.feature_edges.shape == (12, 2)
    assert mesh.diagnostics["volume"] == pytest.approx(112)
    for tag in range(1, 7):
        np.testing.assert_array_equal(
            mesh.surface_for(f"face{tag}"),
            mesh.surface[mesh.boundary_tags == tag],
        )
    with pytest.raises(ValueError, match="order=1"):
        meshers.generate_cad(path, method="mapped-hex8", size=1, order=2)
    with pytest.raises(ValueError, match="budget"):
        meshers.generate_cad(path, method="mapped-hex8", size=1, max_tetrahedra=1)
    tetrahedron = (
        Path(__file__).resolve().parents[3] / "benchmarks/cad/tetrahedron/tetrahedron.step"
    )
    with pytest.raises(ValueError, match="six quadrilateral"):
        meshers.generate_cad(tetrahedron, method="mapped-hex8", size=1)


def test_hex8_rejects_an_interior_fold():
    grid = import_module("meshers._cad_hex_grid")
    # Positive corner determinants, negative at the centre.
    points = np.array(
        [
            [1, 0, 1],
            [0, -1, 2],
            [1, 3, 2],
            [2, -1, 1],
            [1, -2, 3],
            [2, 2, -1],
            [2, 2, 0],
            [0, 3, -1],
        ],
        dtype=float,
    )
    with pytest.raises(meshers.MeshingError, match="Jacobian"):
        grid.hex_metrics(points, np.arange(8)[None, :])


@pytest.mark.parametrize("size", [0.25, 4.0])
def test_genuine_excess_on_straight_sides_and_height(tmp_path, size):
    path = tmp_path / "cube.step"
    side = 4 * size + 1e-6
    _write(primitives.BRepPrimAPI_MakeBox(side, side, side).Shape(), path)
    profile = read_profile(path, size, 10_000)
    assert list(Counter(profile[-2]).values()) == [5] * 4
    mesh = meshers.generate_cad(path, method="prism", size=size)
    assert mesh.diagnostics["layers"] == 5


@pytest.mark.parametrize("order", [1, 2])
def test_prism_explicit_layers_and_exact_budget(tmp_path, order):
    path = tmp_path / "cube.step"
    _write(primitives.BRepPrimAPI_MakeBox(4.0, 4.0, 4.0).Shape(), path)
    options = {"size": 1, "order": order}
    default = meshers.generate_cad(path, **options)
    same = meshers.generate_cad(path, axial_layers=4, **options)
    for field in ("points", "tetrahedra", "surface", "boundary_tags"):
        np.testing.assert_array_equal(getattr(default, field), getattr(same, field))

    count = len(default.tetrahedra) // 4
    mesh = meshers.generate_cad(path, axial_layers=np.int64(1), max_tetrahedra=count, **options)
    assert mesh.diagnostics["layers"] == 1
    assert len(mesh.tetrahedra) == count
    assert set(mesh.boundary_tags) == set(default.boundary_tags)
    with pytest.raises(meshers.MeshingError, match="max_tetrahedra"):
        meshers.generate_cad(path, axial_layers=1, max_tetrahedra=count - 1, **options)
    with pytest.raises(ValueError, match="budget"):
        meshers.generate_cad(path, axial_layers=10**100, max_tetrahedra=count, **options)


@pytest.mark.parametrize("layers", [0, -1, True, 1.5])
def test_prism_invalid_layer_count(layers):
    with pytest.raises((ValueError, TypeError)):
        meshers.generate_cad("unused.step", size=1, axial_layers=layers)


@pytest.mark.parametrize(
    "method",
    ["annular", "annular-hex8", "mapped", "mapped-hex8", "polyhedral", "revolution"],
)
def test_explicit_layers_require_prism(method):
    with pytest.raises(ValueError, match="axial_layers requires"):
        meshers.generate_cad("unused.step", size=1, method=method, axial_layers=1)


def test_default_arc_intervals_and_budget():
    # Exercise exact per-edge budgets before the cap triangulation consumes them.
    sample = import_module("meshers._cad_profile")._interior_points  # ruff: ignore[private-member-access]
    radius = 2.75
    circle = gp.gp_Circ(gp.gp_Ax2(gp.gp_Pnt(1, -3, 5), gp.gp_Dir(3, -2, 1)), radius)
    for angle, expected in (
        (math.pi + 2 * math.ulp(math.pi), 12),
        (math.pi + 1e-10, 13),
        (math.tau, 24),
    ):
        edge = builders.BRepBuilderAPI_MakeEdge(circle, 0, angle).Edge()
        assert len(list(sample(edge, radius, 2, expected, None))) + 1 == expected
        with pytest.raises(ValueError, match="budget"):
            list(sample(edge, radius, 2, expected - 1, None))

    # An explicit size or sag just below the twelve-interval value still requires thirteen.
    edge = builders.BRepBuilderAPI_MakeEdge(circle, 0, math.pi).Edge()
    spacing = radius * math.pi / 12
    sag = 2 * radius * math.sin(math.pi / 48) ** 2
    for size, tolerance in ((spacing - 4 * math.ulp(spacing), None), (2, sag - 8 * math.ulp(sag))):
        assert len(list(sample(edge, radius, size, 13, tolerance))) + 1 == 13
