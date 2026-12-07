# Copyright (c) 2026 Kevin Marchais

"""Check rotational symmetry, meridian geometry, and the original face correspondence."""

import hashlib
import math
from collections import Counter
from importlib import import_module
from importlib.metadata import PackageNotFoundError, distribution
from pathlib import Path

import meshers
import numpy as np
import pytest
from test_cad_profile import (
    _compound,
    _distance,
    _faces_in_file,
    _write,
    builders,
    gp,
    ocp,
    primitives,
)

read_meridian = import_module("tools.cad_reference.revolution").read_meridian


def _revolve(coords, angle=math.tau):
    polygon = builders.BRepBuilderAPI_MakePolygon()
    for r, z in coords:
        polygon.Add(gp.gp_Pnt(r, 0, z))
    polygon.Close()
    face = builders.BRepBuilderAPI_MakeFace(polygon.Wire()).Face()
    return primitives.BRepPrimAPI_MakeRevol(face, gp.gp_Ax1(), angle).Shape()


def _sleeve(angle=math.tau):
    return _revolve([(2, 0), (4, 0), (4, 2), (3.5, 2), (3, 3), (3, 5), (2, 5)], angle)


def _split_sleeve():
    half = _sleeve(math.pi)
    turn = gp.gp_Trsf()
    turn.SetRotation(gp.gp_Ax1(), math.pi)
    other = builders.BRepBuilderAPI_Transform(half, turn, theCopyGeom=True).Shape()
    return ocp.BRepAlgoAPI.BRepAlgoAPI_Fuse(half, other).Shape()


def _check_topology(rz, segments):
    assert len(set(map(tuple, rz))) == len(rz)
    assert Counter(i for segment in segments for i in segment) == dict.fromkeys(range(len(rz)), 2)
    assert len({tuple(sorted(segment)) for segment in segments}) == len(segments)
    assert all(a != b for a, b in segments)


def test_pinned_gmsh_torus():
    try:
        wheel = distribution("gmsh")
    except PackageNotFoundError:
        pytest.skip("install gmsh==4.15.2 for the wheel CAD example")
    if wheel.version != "4.15.2":
        pytest.skip("the STEP example is pinned to gmsh==4.15.2")
    path = next(
        wheel.locate_file(entry)
        for entry in wheel.files
        if entry.as_posix().endswith("/examples/api/step_header_data.stp")
    )
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "8bee5ce2756d42c729566724e61028fc0b6ffea1bb3e6cd8544a9f7a7c079017"
    )
    origin, axial, radial, rz, segments, tags, seams = read_meridian(path, 1, 2000)
    _check_topology(rz, segments)
    r, z = np.asarray(rz).T
    np.testing.assert_allclose((r - 1) ** 2 + z**2, 0.2**2, atol=1e-12)
    lengths = np.linalg.norm(np.diff(np.asarray(rz)[segments], axis=1), axis=2)
    assert lengths.sum() == pytest.approx(math.tau * 0.2, rel=0.002)
    assert min(r) == pytest.approx(0.8)
    assert max(r) == pytest.approx(1.2)
    assert tags == [1] * len(segments)
    assert seams[0] == 0
    # The original seam sits on the positive world X axis.
    np.testing.assert_allclose(origin, [0, 0, 0])
    np.testing.assert_allclose(axial, [0, 0, 1])
    directions = [
        math.cos(s) * np.asarray(radial) + math.sin(s) * np.cross(axial, radial) for s in seams
    ]
    assert min(np.linalg.norm(d - [1, 0, 0]) for d in directions) < 1e-10


def test_transformed_torus_at_fine_spacing(tmp_path):
    path = tmp_path / "tilted-torus.step"
    frame = gp.gp_Ax2(gp.gp_Pnt(3, 5, -12), gp.gp_Dir(1, 2, -3))
    _write(primitives.BRepPrimAPI_MakeTorus(frame, 3.2, 0.7).Shape(), path)
    origin, axial, radial, rz, segments, tags, seams = read_meridian(path, 0.1, 50_000)
    _check_topology(rz, segments)
    np.testing.assert_allclose(origin, frame.Location().Coord())
    np.testing.assert_allclose(axial, frame.Direction().Coord())
    np.testing.assert_allclose(radial, frame.XDirection().Coord(), atol=1e-10)
    r, z = np.asarray(rz).T
    np.testing.assert_allclose((r - 3.2) ** 2 + z**2, 0.7**2, atol=1e-10)
    lengths = np.linalg.norm(np.diff(np.asarray(rz)[segments], axis=1), axis=2)
    assert 0 < lengths.min() <= lengths.max() <= 0.1
    assert seams == [0.0]
    assert set(tags) == {1}


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_profile_of_stepped_tapered_sleeve(tmp_path, ext):
    path = tmp_path / ("stepped" + ext)
    _write(_sleeve(), path)
    origin, axial, radial, rz, segments, tags, _ = read_meridian(path, 0.6, 50_000)
    _check_topology(rz, segments)
    coords = np.asarray(rz)[segments]
    lengths = np.linalg.norm(np.diff(coords, axis=1)[:, 0], axis=1)
    assert 0 < lengths.min() <= lengths.max() <= 0.6 + 1e-6
    faces = _faces_in_file(path)
    assert set(tags) == set(range(1, len(faces) + 1)) == set(range(1, 8))
    # A straight generator sweeps area 2π times its midpoint radius times its length.
    areas = math.tau * coords[:, :, 0].mean(axis=1) * lengths
    for tag, face in enumerate(faces, 1):
        props = ocp.GProp.GProp_GProps()
        ocp.BRepGProp.BRepGProp.SurfaceProperties_s(face, props)
        assert areas[np.asarray(tags) == tag].sum() == pytest.approx(props.Mass(), rel=1e-6)
    for (r, z), tag in zip(coords.mean(axis=1), tags, strict=True):
        for phi in (0.413, 3.653):
            direction = math.cos(phi) * np.asarray(radial) + math.sin(phi) * np.cross(axial, radial)
            point = origin + r * direction + z * np.asarray(axial)
            assert _distance(point, faces[tag - 1]) < 1e-5


def _offset_bore(offset, seam_angle=0.717):
    center = gp.gp_Pnt(-19, 27, -16)
    axis = gp.gp_Dir(-2, 3, 7)
    outer_frame = gp.gp_Ax2(center, axis)
    inner_frame = gp.gp_Ax2(
        center,
        axis,
        outer_frame.XDirection().Rotated(gp.gp_Ax1(center, axis), seam_angle),
    )
    inner_frame.Translate(gp.gp_Vec(outer_frame.XDirection()) * offset)
    outer = primitives.BRepPrimAPI_MakeCylinder(outer_frame, 4, 3).Shape()
    inner = primitives.BRepPrimAPI_MakeCylinder(inner_frame, 2, 3).Shape()
    return ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(outer, inner).Shape(), (outer_frame, inner_frame)


@pytest.mark.parametrize("seam_angle", [0.717, 1.21e-9])
def test_tilted_tube_retains_both_seam_angles(tmp_path, seam_angle):
    shape, frames = _offset_bore(0, seam_angle)
    path = tmp_path / "tilted.step"
    _write(shape, path)
    origin, axial, radial, rz, _, _, seams = read_meridian(path, 0.5, 5000)
    assert len(seams) == 2
    assert seams == sorted(set(seams))
    assert seams[0] == 0
    assert seams[-1] < math.tau
    assert np.asarray([axial, radial]) @ np.asarray([axial, radial]).T == pytest.approx(np.eye(2))
    directions = [
        math.cos(s) * np.asarray(radial) + math.sin(s) * np.cross(axial, radial) for s in seams
    ]
    for frame, r in zip(frames, (4, 2), strict=True):
        # Check each actual OCC seam corner at both tube ends in world coordinates.
        base = np.asarray(frame.Location().Coord()) + r * np.asarray(frame.XDirection().Coord())
        for height in (0, 3):
            expected = base + height * np.asarray(frame.Direction().Coord())
            assert (
                min(
                    np.linalg.norm(origin + radius * direction + z * np.asarray(axial) - expected)
                    for radius, z in rz
                    for direction in directions
                )
                < 1e-8
            )


@pytest.mark.parametrize("ext", [".step", ".iges"])
@pytest.mark.parametrize("tilt", [False, True])
def test_rejects_misaligned_through_bore(tmp_path, ext, tilt):
    outer = primitives.BRepPrimAPI_MakeCylinder(4, 5).Shape()
    # Extend the cutter beyond both caps to keep one connected through bore.
    axis = gp.gp_Dir(2e-5, 0, 1) if tilt else gp.gp_Dir(0, 0, 1)
    center = gp.gp_Pnt(0 if tilt else 2e-8, 0, -1)
    bore = primitives.BRepPrimAPI_MakeCylinder(gp.gp_Ax2(center, axis), 2, 7).Shape()
    path = tmp_path / ("misaligned" + ext)
    _write(ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(outer, bore).Shape(), path)
    with pytest.raises(ValueError, match=r"axis|concentric|circular rims|perpendicular"):
        meshers.generate_cad(path, method="revolution", size=1, max_tetrahedra=2000)


def _blind_bore():
    # The pocket ends in the wall and a section in the XZ plane misses it entirely.
    axis = gp.gp_Ax2(gp.gp_Pnt(0, 4.5, 1.1), gp.gp_Dir(0, -1, 0))
    bore = primitives.BRepPrimAPI_MakeCylinder(axis, 0.4, 1.1).Shape()
    return ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(_sleeve(), bore).Shape()


@pytest.mark.parametrize(
    ("make_shape", "message"),
    [
        (_blind_bore, "rotation axis|trims|full turn"),
        (lambda: _offset_bore(2e-6)[0], "concentric|rotation axis"),
        (_split_sleeve, "rims|full turn|seam"),
        (lambda: _revolve([(2, 0), (4, 5), (2, 5), (4, 0)]), "self-intersections"),
        (lambda: primitives.BRepPrimAPI_MakeTorus(2.0, 2.0).Shape(), "clear of the axis"),
        (lambda: primitives.BRepPrimAPI_MakeSphere(2.0).Shape(), "surface of revolution"),
        (lambda: _sleeve(math.pi * 1.8), "rims|perpendicular|full turn|seam"),
        (lambda: primitives.BRepPrimAPI_MakeCylinder(3, 4).Shape(), "clear of the rotation axis"),
        (lambda: primitives.BRepPrimAPI_MakeBox(2, 4, 6).Shape(), "rotation axis"),
        (lambda: primitives.BRepPrimAPI_MakeBox(2, 4, 6).TopFace(), "watertight"),
        (lambda: _compound(_sleeve(), _offset_bore(0)[0]), "one solid"),
    ],
    ids=[
        "blind-radial-pocket",
        "eccentric-bore",
        "split-face-tags",
        "crossed-walls",
        "horn-torus",
        "sphere",
        "partial-turn",
        "solid-cylinder",
        "box",
        "open",
        "two-solids",
    ],
)
def test_rejects_unsupported_geometry(tmp_path, make_shape, message):
    path = tmp_path / "rejected.step"
    _write(make_shape(), path)
    with pytest.raises(ValueError, match=message):
        meshers.generate_cad(path, method="revolution", size=1, max_tetrahedra=10_000)


@pytest.mark.parametrize("size", [1e-320, 0.4])
def test_preflights_sampling_budget(tmp_path, size):
    path = tmp_path / "budget.step"
    _write(_sleeve(), path)
    with pytest.raises(ValueError, match="budget"):
        meshers.generate_cad(path, method="revolution", size=size, max_tetrahedra=50)


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_periodic_sleeve_volume_and_labels(tmp_path, ext):
    path = tmp_path / ("stepped" + ext)
    _write(_sleeve(), path)
    mesh = meshers.generate_cad(path, method="revolution", size=0.8, chord_tolerance=0.02)

    # Integrate the three axial sections of the sleeve independently of OCC.
    annular_sections = 2 * 4**2 + (3.5**2 + 3.5 * 3 + 3**2) / 3 + 2 * 3**2 - 5 * 2**2
    n = mesh.diagnostics["layers"]
    polygon_volume = n / 2 * math.sin(math.tau / n) * annular_sections
    corners = mesh.points[mesh.tetrahedra]
    volumes = np.linalg.det(corners[:, 1:] - corners[:, :1]) / 6
    assert volumes.min() > 0
    assert volumes.sum() == pytest.approx(polygon_volume, rel=1e-7)
    assert mesh.diagnostics["volume"] == pytest.approx(volumes.sum())
    assert len(np.unique(mesh.points, axis=0)) == len(mesh.points)
    assert set(mesh.boundary_tags) == set(range(1, 8))
    # Every corner on each wall must lie on its original trimmed CAD face.
    for tag, face in enumerate(_faces_in_file(path), 1):
        ids = np.unique(mesh.surface[mesh.boundary_tags == tag])
        assert max(_distance(p, face) for p in mesh.points[ids]) < 1e-5


def test_torus_chord_sag_in_both_directions(tmp_path):
    path = tmp_path / "torus.step"
    _write(primitives.BRepPrimAPI_MakeTorus(3.0, 0.7).Shape(), path)
    sag = 0.004
    mesh = meshers.generate_cad(path, method="revolution", size=2, chord_tolerance=sag)
    triangles = mesh.points[mesh.surface]
    mid = (triangles + np.roll(triangles, 1, axis=1)) / 2
    radii = np.linalg.norm(mid[:, :, :2], axis=2)
    tube_radius = np.hypot(radii - 3, mid[:, :, 2])
    # Diagonals cross both a meridian arc and an azimuthal arc.
    assert abs(tube_radius - 0.7).max() <= 2 * sag
    n = mesh.diagnostics["layers"]
    assert 3.7 * (1 - math.cos(math.pi / n)) <= sag
    seam = mesh.points[np.unique(mesh.surface)]
    seam = seam[(abs(seam[:, 1]) < 1e-9) & (seam[:, 0] > 0)]
    angles = np.sort(np.arctan2(seam[:, 2], seam[:, 0] - 3))
    gaps = np.diff(angles, append=angles[0] + math.tau)
    assert 0.7 * (1 - np.cos(gaps.max() / 2)) <= sag
    assert set(mesh.boundary_tags) == {1}
    assert mesh.diagnostics["volume"] == pytest.approx(2 * math.pi**2 * 3 * 0.7**2, rel=0.01)


@pytest.mark.parametrize("ext", [".step", ".iges"])
def test_quadratic_torus(ext):
    path = Path(__file__).resolve().parents[3] / "benchmarks/cad/corpus" / ("tilted-torus" + ext)
    frame = gp.gp_Ax2(gp.gp_Pnt(3, 5, -12), gp.gp_Dir(1, 2, -3))
    mesh = meshers.generate_cad(path, method="revolution", size=1, order=2)
    assert mesh.tetrahedra.shape[1] == 10
    assert mesh.surface.shape[1] == 6
    assert set(mesh.boundary_tags) == {1}
    wall = mesh.points[np.unique(mesh.surface)] - frame.Location().Coord()
    axis = np.asarray(frame.Direction().Coord())
    height = wall @ axis
    radius = np.linalg.norm(wall - height[:, None] * axis, axis=1)
    np.testing.assert_allclose(np.hypot(radius - 3.2, height), 0.7, atol=1e-7)
    assert mesh.diagnostics["volume"] == pytest.approx(2 * math.pi**2 * 3.2 * 0.7**2, rel=1e-3)


@pytest.mark.parametrize("ext", [".step", ".iges"])
@pytest.mark.parametrize("oblique", [False, True])
def test_quadratic_tilted_stepped_sleeve(tmp_path, ext, oblique):
    path = tmp_path / ("tilted-sleeve" + ext)
    turn = gp.gp_Trsf()
    if not oblique:
        turn.SetRotation(gp.gp_Ax1(gp.gp_Pnt(), gp.gp_Dir(1, 0, 0)), math.pi / 2)
    else:
        turn.SetRotation(gp.gp_Ax1(gp.gp_Pnt(3, -1, 2), gp.gp_Dir(1, 2, -3)), 0.81)
    _write(builders.BRepBuilderAPI_Transform(_sleeve(), turn, theCopyGeom=True).Shape(), path)
    mesh = meshers.generate_cad(path, method="revolution", size=1, order=2)
    assert mesh.tetrahedra.shape[1] == 10
    assert mesh.surface.shape[1] == 6
    assert mesh.diagnostics["minimum_jacobian_ratio"] > 0
    exact = math.pi * (32 + (3.5**2 + 3.5 * 3 + 9) / 3 + 18 - 20)
    assert mesh.diagnostics["volume"] == pytest.approx(exact, rel=1e-4)
    assert set(mesh.boundary_tags) == set(range(1, 8))
    for tag, face in enumerate(_faces_in_file(path), 1):
        ids = np.unique(mesh.surface[mesh.boundary_tags == tag])
        assert max(_distance(p, face) for p in mesh.points[ids]) < 1e-5
    # Recover the original meridian half-plane after the rigid transform.
    inverse = turn.Inverted()
    local = np.array([gp.gp_Pnt(*p).Transformed(inverse).Coord() for p in mesh.points])
    on_seam = (abs(local[:, 1]) < 1e-6) & (local[:, 0] > 0)
    links = set()
    for tri in mesh.surface:
        for i in range(3):
            a, mid, b = tri[i], tri[3 + i], tri[(i + 1) % 3]
            if on_seam[[a, mid, b]].all():
                links.update((tuple(sorted((a, mid))), tuple(sorted((mid, b)))))
    degree = Counter(node for edge in links for node in edge)
    assert set(degree.values()) == {2}
    assert set(degree) == set(np.unique(mesh.surface)[on_seam[np.unique(mesh.surface)]])
    perimeter = 5 + 2 + 2 + 0.5 + math.hypot(0.5, 1) + 2 + 1
    assert sum(np.linalg.norm(local[a] - local[b]) for a, b in links) == pytest.approx(perimeter)


def test_thin_sleeve_requires_full_projection(tmp_path):
    path = tmp_path / "thin.step"
    _write(_revolve([(2, 0), (2.05, 0), (2.05, 1), (2, 1)]), path)
    with pytest.raises(meshers.MeshingError, match="finer angular spacing"):
        meshers.generate_cad(path, method="revolution", order=2, size=2, chord_tolerance=0.1)
    mesh = meshers.generate_cad(path, method="revolution", order=2, size=2, chord_tolerance=0.001)
    assert mesh.diagnostics["volume"] == pytest.approx(math.pi * (2.05**2 - 2**2), rel=1e-5)
    assert mesh.diagnostics["minimum_jacobian_ratio"] > 0


@pytest.mark.parametrize("order", [1, 2])
def test_close_rotated_seams_use_distinct_wall_edges(tmp_path, order):
    shape, frames = _offset_bore(0, 1.21e-9)
    path = tmp_path / "close.step"
    _write(shape, path)
    mesh = meshers.generate_cad(path, method="revolution", order=order, size=0.75)
    assert mesh.diagnostics["layers"] == 34
    for frame, radius, tag in zip(frames, (4, 2), (1, 4), strict=True):
        wall = mesh.points[np.unique(mesh.surface[mesh.boundary_tags == tag])]
        start = np.array(frame.Location().Coord()) + radius * np.array(frame.XDirection().Coord())
        for height in (0, 3):
            endpoint = start + height * np.array(frame.Direction().Coord())
            assert np.linalg.norm(wall - endpoint, axis=1).min() < 1e-10


@pytest.mark.parametrize("order", [1, 2])
def test_conflicting_original_trim_keeps_global_sectors(tmp_path, order):
    source = Path(__file__).resolve().parents[3] / "benchmarks/cad/corpus/oblique-transfer.iges"
    iges = source.read_bytes()
    # Displace one endpoint of the original type 110 seam by 1e-9 inch.
    line = b"110,0.168658107,-3.330105882E-02,0.12916302,0.200214379,"
    assert iges.count(line) == 1
    conflicting = tmp_path / "conflicting.iges"
    conflicting.write_bytes(iges.replace(line, line.replace(b"168658107", b"168658108")))
    mesh = meshers.generate_cad(conflicting, size=0.9375, method="revolution", order=order)
    assert mesh.diagnostics["layers"] == 28
    assert len(mesh.tetrahedra) == 1932
