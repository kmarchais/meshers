# Copyright (c) 2026 Kevin Marchais

"""Extract a full ring torus or a coaxial sleeve with a piecewise straight meridian."""

from __future__ import annotations

import math
from collections import Counter
from itertools import pairwise
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np
from meshers import Mesh, _meshers  # ruff: ignore[import-private-name] - replay the sweep from a controlled meridian.
from meshers.cad import QUADRATIC_ORDER
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Check
from OCP.GC import GC_MakeSegment
from OCP.GeomAbs import (
    GeomAbs_BSplineCurve,
    GeomAbs_Circle,
    GeomAbs_Cone,
    GeomAbs_Cylinder,
    GeomAbs_Line,
    GeomAbs_Plane,
    GeomAbs_SurfaceOfRevolution,
    GeomAbs_Torus,
)
from OCP.GeomAdaptor import GeomAdaptor_Curve
from OCP.gp import gp_Ax2, gp_Dir, gp_Lin, gp_Pnt, gp_Vec
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

from .exchange import LINEAR_MM, _read_shape, circle_sectors, index_shapes, read_solid

if TYPE_CHECKING:
    from pathlib import Path

    from OCP.gp import gp_Ax1
    from OCP.TopoDS import TopoDS_Face
    from OCP.TopTools import TopTools_IndexedMapOfShape

_Vector = tuple[float, float, float]
_Meridian = tuple[
    _Vector,
    _Vector,
    _Vector,
    list[tuple[float, float]],
    list[tuple[int, int]],
    list[int],
    list[float],
]
# Compare axes more strictly than OCCT's IGES sewing tolerance. These tolerances
# allow for STEP direction cosines and full-period parameters rounded by the writer.
_AXIS_MM = 1e-9
# Cap positional axis error at one tenth of the OCC face tolerance on the sleeve.
_COAXIAL_MM = 1e-8
_ANGLE = 1e-9
_CIRCLE_SEGMENTS = 32
_RIMS_PER_FACE = 2
_Generator = tuple[GeomAdaptor_Curve, tuple[int, int]]


def _axis(surface: BRepAdaptor_Surface) -> gp_Ax1 | None:
    kind = surface.GetType()
    if kind == GeomAbs_Plane:
        return None
    if kind == GeomAbs_Cylinder:
        return surface.Cylinder().Axis()
    if kind == GeomAbs_Cone:
        return surface.Cone().Axis()
    if kind == GeomAbs_Torus:
        return surface.Torus().Axis()
    if kind == GeomAbs_SurfaceOfRevolution:
        return surface.AxeOfRevolution()
    msg = "Expected a plane or an exact surface of revolution"
    raise ValueError(msg)


def _annular_face(
    face: TopoDS_Face,
    surface: BRepAdaptor_Surface,
    frame: gp_Ax2,
    edges: TopTools_IndexedMapOfShape,
) -> _Generator:
    plane = surface.Plane()
    if not plane.Axis().Direction().IsParallel(frame.Direction(), _ANGLE):
        msg = "Each planar face must be perpendicular to the rotation axis"
        raise ValueError(msg)
    rings = []
    for shape in index_shapes(face, TopAbs_EDGE):
        edge = TopoDS.Edge_s(shape)
        trim = BRepAdaptor_Curve2d(edge, face)
        if (
            trim.GetType() != GeomAbs_Circle
            or not BRep_Tool.IsClosed_s(edge)
            or abs(trim.LastParameter() - trim.FirstParameter() - math.tau) > _ANGLE
        ):
            msg = "A planar revolution face requires complete circular rims"
            raise ValueError(msg)
        circle = trim.Circle()
        center = surface.Value(*circle.Location().Coord())
        if (
            gp_Lin(frame.Axis()).Distance(center) > min(_COAXIAL_MM, BRep_Tool.Tolerance_s(face))
            or circle.Radius() <= LINEAR_MM
        ):
            msg = "Planar rims must be concentric and clear of the rotation axis"
            raise ValueError(msg)
        point = center.Translated(gp_Vec(frame.XDirection()) * circle.Radius())
        rings.append((edges.FindIndex(edge), point))
    if len(rings) != _RIMS_PER_FACE or rings[0][1].Distance(rings[1][1]) <= LINEAR_MM:
        msg = "Each planar face must be an annulus strictly clear of the rotation axis"
        raise ValueError(msg)
    (a, p), (b, q) = rings
    return GeomAdaptor_Curve(GC_MakeSegment(p, q).Value()), (a, b)


def _revolved_face(
    face: TopoDS_Face,
    edges: TopTools_IndexedMapOfShape,
) -> _Generator:
    # Inspect every occurrence in UV space. A full-period rectangular trim has
    # two complete orbits joined by two copies of the same topological U seam.
    # This includes a torus, where the two V limits also share one edge.
    rims = []
    seams = []
    explorer = TopExp_Explorer(face, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge_s(explorer.Current())
        explorer.Next()
        trim = BRepAdaptor_Curve2d(edge, face)
        if trim.GetType() != GeomAbs_Line and not (
            trim.GetType() == GeomAbs_BSplineCurve
            and trim.NbPoles() == 2  # ruff: ignore[magic-value-comparison] - a single straight span.
            and not trim.IsPeriodic()
        ):
            msg = "Revolution faces require straight isoparametric trims"
            raise ValueError(msg)
        u0, v0 = trim.Value(trim.FirstParameter()).Coord()
        u1, v1 = trim.Value(trim.LastParameter()).Coord()
        key = edges.FindIndex(edge)
        if abs(abs(u1 - u0) - math.tau) <= _ANGLE and abs(v1 - v0) <= _AXIS_MM:
            rims.append(((v0 + v1) / 2, key))
        elif abs(u1 - u0) <= _ANGLE and BRep_Tool.IsClosed_s(edge, face):
            seams.append(((u0 + u1) / 2, key))
        else:
            msg = "A revolution face must span a full turn between circular rims"
            raise ValueError(msg)
    if len(rims) != _RIMS_PER_FACE or len(seams) != len(rims):
        msg = "Expected two circular rims and one periodic meridian seam"
        raise ValueError(msg)
    (u0, seam_a), (u1, seam_b) = sorted(seams)
    if seam_a != seam_b or abs(u1 - u0 - math.tau) > _ANGLE:
        msg = "Expected a full-period meridian seam"
        raise ValueError(msg)
    (v0, a), (v1, b) = sorted(rims)
    return GeomAdaptor_Curve(BRep_Tool.Surface_s(face).UIso(u0), v0, v1), (a, b)


def _spoke(frame: gp_Ax2, point: gp_Pnt) -> gp_Vec:
    offset = gp_Vec(frame.Location(), point)
    axial = gp_Vec(frame.Direction())
    return offset - axial * offset.Dot(axial)


def _seam_angle(
    frame: gp_Ax2,
    curve: GeomAdaptor_Curve,
    *,
    single_face: bool,
) -> float:
    first, last = curve.FirstParameter(), curve.LastParameter()
    start = _spoke(frame, curve.Value(first))
    if start.Magnitude() <= LINEAR_MM:
        msg = "The solid must be strictly clear of the rotation axis"
        raise ValueError(msg)
    radial = gp_Dir(start)
    normal = frame.Direction().Crossed(radial)
    if curve.GetType() == GeomAbs_Line:
        end = _spoke(frame, curve.Value(last))
        # A straight segment lies on one open radial half-plane iff both ends do.
        if end.Dot(gp_Vec(radial)) <= LINEAR_MM or abs(end.Dot(gp_Vec(normal))) > _AXIS_MM:
            msg = "A straight generator must stay in one half-plane clear of the rotation axis"
            raise ValueError(msg)
    elif (
        single_face and curve.GetType() == GeomAbs_Circle and abs(last - first - math.tau) <= _ANGLE
    ):
        circle = curve.Circle()
        center = _spoke(frame, circle.Location())
        if (
            not circle.Axis().Direction().IsParallel(normal, _ANGLE)
            or abs(center.Dot(gp_Vec(normal))) > _AXIS_MM
            or center.Dot(gp_Vec(radial)) - circle.Radius() <= LINEAR_MM
        ):
            msg = "The circular meridian must form a ring torus strictly clear of the axis"
            raise ValueError(msg)
    else:
        msg = "Expected straight sleeve generators or one full circular ring-torus generator"
        raise ValueError(msg)
    return math.atan2(start.Dot(gp_Vec(frame.YDirection())), start.Dot(gp_Vec(frame.XDirection())))


def _generators(
    faces: list[TopoDS_Face],
    edges: TopTools_IndexedMapOfShape,
) -> tuple[gp_Ax2, list[_Generator], list[float]]:
    surfaces = [BRepAdaptor_Surface(face) for face in faces]
    axes = [_axis(surface) for surface in surfaces]
    axis = next((a for a in axes if a is not None), None)
    if axis is None:
        msg = "Expected a curved face defining an unambiguous rotation axis"
        raise ValueError(msg)
    frame = gp_Ax2(axis.Location(), axis.Direction())
    curves = []
    angles = []
    for face, surface, other in zip(faces, surfaces, axes, strict=True):
        if other is None:
            curves.append(_annular_face(face, surface, frame, edges))
            continue
        axis_offset = gp_Lin(axis).Distance(other.Location())
        if not axis.Direction().IsParallel(other.Direction(), _ANGLE) or axis_offset > min(
            _COAXIAL_MM,
            BRep_Tool.Tolerance_s(face),
        ):
            msg = "All curved CAD faces must share one rotation axis"
            raise ValueError(msg)
        curve, rims = _revolved_face(face, edges)
        angles.append(_seam_angle(frame, curve, single_face=len(faces) == 1))
        curves.append((curve, rims))
    # Put the mesh cut on a CAD seam to avoid an extra sliver of angular cells.
    cut = angles[0]
    frame.Rotate(axis, cut)
    seams = [0.0]
    for angle in sorted((angle - cut) % math.tau for angle in angles):
        if angle - seams[-1] > _ANGLE and math.tau - angle > _ANGLE:
            seams.append(angle)
    return frame, curves, seams


def _sample_counts(
    generators: list[_Generator],
    size: float,
    budget: int,
    chord_tolerance: float | None,
) -> list[int]:
    # B boundary vertices need at least B-2 section triangles. A full turn needs
    # at least three angular sectors, each with three tetrahedra per triangle.
    remaining = 2 + budget // 9
    counts = []
    for curve, _ in generators:
        length = curve.LastParameter() - curve.FirstParameter()
        minimum = 1
        if curve.GetType() == GeomAbs_Circle:
            length *= curve.Circle().Radius()
            minimum = (
                _CIRCLE_SEGMENTS
                if chord_tolerance is None
                else circle_sectors(curve.Circle().Radius(), chord_tolerance, budget)
            )
        count = max(minimum, length / size)
        if count > remaining:
            msg = "Sampling the CAD meridian would exceed the tetrahedron budget"
            raise ValueError(msg)
        counts.append(math.ceil(count))
        remaining -= counts[-1]
    return counts


def _sample(
    frame: gp_Ax2,
    generators: list[_Generator],
    counts: list[int],
) -> tuple[list[tuple[float, float]], list[tuple[int, int]], list[int]]:
    segments = []
    tags = []
    rz: list[tuple[float, float]] = []
    axis = gp_Lin(frame.Axis())
    axial = gp_Vec(frame.Direction())
    ring_nodes: dict[int, int] = {}

    def add_point(point: gp_Pnt, rim: int | None = None) -> int:
        offset = gp_Vec(frame.Location(), point)
        coords = (axis.Distance(point), offset.Dot(axial))
        if rim is not None and rim in ring_nodes:
            i = ring_nodes[rim]
            if math.dist(coords, rz[i]) > LINEAR_MM:
                msg = "Adjacent CAD faces disagree at their shared circular rim"
                raise ValueError(msg)
            return i
        if rim is not None:
            ring_nodes[rim] = len(rz)
        rz.append(coords)
        return len(rz) - 1

    for tag, ((curve, (a, b)), n) in enumerate(zip(generators, counts, strict=True), 1):
        start, stop = curve.FirstParameter(), curve.LastParameter()
        chain = [add_point(curve.Value(start), a)]
        chain.extend(add_point(curve.Value(start + (stop - start) * i / n)) for i in range(1, n))
        chain.append(add_point(curve.Value(stop), b))
        segments.extend(pairwise(chain))
        tags.extend([tag] * n)

    degrees = Counter(k for segment in segments for k in segment)
    if len(set(rz)) != len(rz) or set(degrees.values()) != {2}:
        msg = "CAD meridian segments must form disjoint closed loops"
        raise ValueError(msg)
    return rz, segments, tags


def read_meridian(
    path: Path,
    size: float,
    max_tetrahedra: int,
    chord_tolerance: float | None = None,
) -> _Meridian:
    """Read one full ring torus or piecewise straight sleeve in millimetres.

    Each curved wall must be one full-period face. A planar face must be a
    concentric annulus. Each edge in the meridian therefore keeps one face tag
    through the entire turn, including across the periodic mesh cut.

    Returns:
        Axis origin, axial and radial unit vectors, (radius, signed height)
        samples, zero-based segment endpoints, original one-based OCC face tags
        per segment, and sorted seam angles in [0, 2π) including zero. Positive
        angles turn the radial vector toward axial cross radial.
    """
    return read_revolution(path, size, max_tetrahedra, chord_tolerance)[0]


def read_revolution(
    path: Path,
    size: float,
    max_tetrahedra: int,
    chord_tolerance: float | None,
) -> tuple[_Meridian, tuple[float, float, float] | None]:
    """Return the sampled meridian and exact ring-torus parameters when available.

    Raises:
        ValueError: Unsupported solid, invalid size, or unaffordable sampling.
    """
    if not math.isfinite(size) or size <= 0 or max_tetrahedra <= 0:
        msg = "CAD size and tetrahedron budget must be positive and size must be finite"
        raise ValueError(msg)
    solid, faces = read_solid(path)
    frame, generators, seams = _generators(faces, index_shapes(solid, TopAbs_EDGE))
    counts = _sample_counts(generators, size, max_tetrahedra, chord_tolerance)
    # Shell topology alone can pass a sleeve whose two conical faces cross.
    if not BRepAlgoAPI_Check(solid, bTestSE=False, bTestSI=True).IsValid():
        msg = "Revolution requires a solid without self-intersections"
        raise ValueError(msg)
    rz, segments, tags = _sample(frame, generators, counts)
    torus = None
    curve = generators[0][0]
    if len(generators) == 1 and curve.GetType() == GeomAbs_Circle:
        circle = curve.Circle()
        center = circle.Location()
        torus = (
            gp_Lin(frame.Axis()).Distance(center),
            gp_Vec(frame.Location(), center).Dot(gp_Vec(frame.Direction())),
            circle.Radius(),
        )
    return (
        frame.Location().Coord(),
        frame.Direction().Coord(),
        frame.XDirection().Coord(),
        rz,
        segments,
        tags,
        seams,
    ), torus


def _wall_rim_points(face: TopoDS_Face, targets: list[gp_Pnt]) -> list[list[gp_Pnt]] | None:
    """Match both ends of each original straight trim to the sewn generator.

    Returns:
        Trim endpoints in generator order, or None for an unsupported or ambiguous trim.
    """
    pairs = []
    for edge in index_shapes(face, TopAbs_EDGE):
        curve = BRepAdaptor_Curve(TopoDS.Edge_s(edge))
        if curve.IsClosed():
            continue
        if curve.GetType() != GeomAbs_Line:
            return None
        ends = [curve.Value(t) for t in (curve.FirstParameter(), curve.LastParameter())]
        first, last = (min(ends, key=target.Distance) for target in targets)
        if first is last:
            return None
        pairs.append([first, last])
    return pairs or None


def _original_rim_endpoints(
    path: Path,
    frame: gp_Ax2,
    rz: list[tuple[float, float]],
    chains: dict[int, list[int]],
) -> dict[int, gp_Pnt] | None:
    faces = index_shapes(_read_shape(path), TopAbs_FACE)
    endpoints: dict[int, gp_Pnt] = {}
    for tag, chain in chains.items():
        face = TopoDS.Face_s(faces.FindKey(tag))
        if BRepAdaptor_Surface(face).GetType() == GeomAbs_Plane:
            continue
        rims = (chain[0], chain[-1])
        targets = [
            frame.Location().Translated(
                gp_Vec(frame.XDirection()) * rz[i][0] + gp_Vec(frame.Direction()) * rz[i][1],
            )
            for i in rims
        ]
        pairs = _wall_rim_points(face, targets)
        if pairs is None:
            return None
        for pair in pairs:
            for i, point in zip(rims, pair, strict=True):
                offset = gp_Vec(frame.Location(), point)
                coords = (_spoke(frame, point).Magnitude(), offset.Dot(gp_Vec(frame.Direction())))
                if math.dist(coords, rz[i]) > LINEAR_MM:
                    return None
                if endpoints.setdefault(i, point).Distance(point) > 64 * math.ulp(rz[i][0]):
                    return None
    return endpoints


def close_seam_phases(path: Path, meridian: _Meridian, pitch: float) -> list[float] | None:
    """Prescribe straight trim phases when all retained cuts occupy a millionth of a sector.

    Returns:
        One phase per sampled meridian vertex, or None to retain the original sectors.
    """
    origin, axis, radial, rz, segments, tags, seams = meridian
    limit = 1e-6 * pitch
    if len(seams) == 1 or any(abs(math.remainder(a, math.tau)) > limit for a in seams):
        return None
    frame = gp_Ax2(gp_Pnt(*origin), gp_Dir(*axis), gp_Dir(*radial))
    chains: dict[int, list[int]] = {}
    for (a, b), tag in zip(segments, tags, strict=True):
        chains.setdefault(tag, [a]).append(b)
    endpoints = _original_rim_endpoints(path, frame, rz, chains)
    if endpoints is None:
        return None
    angles = {}
    for i, point in endpoints.items():
        spoke = _spoke(frame, point)
        angle = math.atan2(
            spoke.Dot(gp_Vec(frame.YDirection())),
            spoke.Dot(gp_Vec(frame.XDirection())),
        )
        if abs(angle) > limit:
            return None
        angles[i] = angle
    return _interpolate_rim_phases(len(rz), chains, angles)


def _interpolate_rim_phases(
    count: int,
    chains: dict[int, list[int]],
    angles: dict[int, float],
) -> list[float] | None:
    phases = [0.0] * count
    for chain in chains.values():
        a, b = chain[0], chain[-1]
        if a not in angles or b not in angles:
            return None
        phases[a], phases[b] = angles[a], angles[b]
        for k, i in enumerate(chain[1:-1], 1):
            phases[i] = angles[a] + (angles[b] - angles[a]) * k / (len(chain) - 1)
    return phases


def generate_revolution(  # ruff: ignore[too-many-arguments] - substitute for generate_cad in sleeve trials.
    path: Path,
    *,
    size: float,
    method: str = "revolution",
    order: int = 1,
    max_tetrahedra: int = 2_000_000,
    chord_tolerance: float | None = None,
) -> Mesh:
    """Replay sleeve controls that alter meridian sampling or seam closure.

    Returns:
        The mesh from the sampled OCP meridian and the native sweep kernel.

    Raises:
        ValueError: The requested method is outside this replay.
    """
    if method != "revolution":
        msg = "This replay requires method='revolution'"
        raise ValueError(msg)
    started = perf_counter()
    meridian, torus = read_revolution(path, size, max_tetrahedra, chord_tolerance)
    outer_radius = max(r for r, _ in meridian[3])
    sectors = circle_sectors(outer_radius, chord_tolerance, max_tetrahedra)
    phases = None
    if torus is None:
        phases = close_seam_phases(path, meridian, min(size / outer_radius, math.tau / sectors))
    imported = perf_counter()
    result = _meshers.mesh_cad_revolution(
        *meridian,
        size,
        max_tetrahedra,
        sectors,
        torus if order == QUADRATIC_ORDER else None,
        quadratic_sleeve=order == QUADRATIC_ORDER and torus is None,
        phases=phases,
    )
    result["diagnostics"].update(
        backend="cad-revolution",
        chord_tolerance_mm=chord_tolerance,
        cad_profile_seconds=imported - started,
        native_mesh_seconds=perf_counter() - imported,
    )
    return Mesh(**result, periodic_pairs=tuple(np.empty((0, 2), dtype=np.int64) for _ in range(3)))
