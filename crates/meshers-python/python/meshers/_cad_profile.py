# Copyright (c) 2026 Kevin Marchais

"""Extract a planar cross section and its face labels from a right prism."""

from __future__ import annotations

import math
from collections import Counter
from itertools import combinations, pairwise
from operator import itemgetter
from typing import TYPE_CHECKING

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeVertex,
    BRepBuilderAPI_Sewing,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepLib import BRepLib
from OCP.GCPnts import GCPnts_AbscissaPoint, GCPnts_UniformAbscissa
from OCP.GeomAbs import GeomAbs_Cylinder, GeomAbs_Line, GeomAbs_Plane
from OCP.gp import gp_Ax2, gp_Circ, gp_Cylinder, gp_Dir, gp_Lin, gp_Pln, gp_Vec
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Reader
from OCP.ShapeAnalysis import ShapeAnalysis_CanonicalRecognition
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import (
    TopAbs_COMPOUND,
    TopAbs_EDGE,
    TopAbs_FACE,
    TopAbs_SHELL,
    TopAbs_SOLID,
    TopAbs_VERTEX,
)
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS, TopoDS_Iterator
from OCP.TopTools import TopTools_IndexedMapOfShape

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path

    from OCP.gp import gp_Pnt
    from OCP.TopAbs import TopAbs_ShapeEnum
    from OCP.TopoDS import TopoDS_Edge, TopoDS_Face, TopoDS_Shape

_Vector = tuple[float, float, float]
_Profile = tuple[
    _Vector,
    _Vector,
    _Vector,
    _Vector,
    list[tuple[float, float]],
    list[tuple[int, int]],
    list[int],
    tuple[int, int],
]
# OCCT's IGES translator approximates some trimming curves at its default 1e-5 mm precision.
_LINEAR_MM = 1e-5
_ANGULAR_RAD = 1e-9
_MIN_CIRCLE_SEGMENTS = 24
_ANNULAR_WALLS = 2


def _index(shape: TopoDS_Shape, kind: TopAbs_ShapeEnum) -> TopTools_IndexedMapOfShape:
    items = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, items)
    return items


def _parts(shape: TopoDS_Shape) -> Iterator[TopoDS_Shape]:
    if shape.ShapeType() == TopAbs_COMPOUND:
        children = TopoDS_Iterator(shape)
        while children.More():
            yield from _parts(children.Value())
            children.Next()
    else:
        yield shape


def _read_shape(path: Path) -> TopoDS_Shape:
    suffix = path.suffix.lower()
    if suffix in {".igs", ".iges"}:
        reader = IGESControl_Reader()
    elif suffix in {".stp", ".step"}:
        reader = STEPControl_Reader()
    else:
        msg = "Expected a STEP (.step, .stp) or IGES (.iges, .igs) file"
        raise ValueError(msg)
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        msg = f"OpenCASCADE could not read {path}"
        raise OSError(msg)
    if isinstance(reader, STEPControl_Reader):
        reader.SetSystemLengthUnit(1.0)
    else:
        reader.IGESModel().ChangeGlobalSection().SetCascadeUnit(1.0)
    roots = reader.NbRootsForTransfer()
    if not roots or reader.TransferRoots() != roots:
        msg = "OpenCASCADE could not transfer all CAD roots"
        raise ValueError(msg)

    return reader.OneShape()


def _solid_faces(shape: TopoDS_Shape) -> list[TopoDS_Face]:
    parts = list(_parts(shape))
    # OCC's 1-based face order is the public boundary tag, including for IGES face sets.
    faces = [TopoDS.Face_s(face) for face in _index(shape, TopAbs_FACE)]
    if len(parts) == 1 and parts[0].ShapeType() == TopAbs_SOLID:
        solid = TopoDS.Solid_s(parts[0])
    elif parts and all(part.ShapeType() in {TopAbs_FACE, TopAbs_SHELL} for part in parts):
        sew = BRepBuilderAPI_Sewing(_LINEAR_MM)
        sew.Add(shape)
        sew.Perform()
        shell = sew.SewedShape()
        if (
            shell.IsNull()
            or shell.ShapeType() != TopAbs_SHELL
            or sew.NbFreeEdges()
            or sew.NbMultipleEdges()
            or sew.NbDeletedFaces()
        ):
            msg = "CAD faces must sew to one watertight shell without loose geometry"
            raise ValueError(msg)
        solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(shell)).Solid()
        faces = [TopoDS.Face_s(sew.ModifiedSubShape(face)) for face in faces]
        sewn_faces = _index(solid, TopAbs_FACE)
        if sorted(sewn_faces.FindIndex(face) for face in faces) != list(
            range(1, len(sewn_faces) + 1),
        ):
            msg = "Sewing changed the CAD face correspondence"
            raise ValueError(msg)
    else:
        msg = "Expected one solid without loose edges, vertices, or additional bodies"
        raise ValueError(msg)

    shells = _index(solid, TopAbs_SHELL)
    if (
        len(shells) != 1
        or not BRep_Tool.IsClosed_s(shells.FindKey(1))
        or not BRepLib.OrientClosedSolid_s(solid)
        or not BRepCheck_Analyzer(solid).IsValid()
    ):
        msg = "Expected one valid watertight shell without internal cavities"
        raise ValueError(msg)
    return faces


def _support(face: TopoDS_Face) -> gp_Pln | gp_Cylinder:
    surface = BRepAdaptor_Surface(face)
    if surface.GetType() == GeomAbs_Plane:
        return surface.Plane()
    if surface.GetType() == GeomAbs_Cylinder:
        return surface.Cylinder()
    # IGES can represent the same wall as a trimmed surface of revolution or extrusion.
    recognize = ShapeAnalysis_CanonicalRecognition(face)
    plane, cylinder = gp_Pln(), gp_Cylinder()
    if recognize.IsPlane(_LINEAR_MM, plane):
        return plane
    if recognize.IsCylinder(_LINEAR_MM, cylinder):
        return cylinder
    msg = "A right prism requires planar caps and planar or cylindrical walls"
    raise ValueError(msg)


def _translated_edge(bottom: TopoDS_Edge, top: TopoDS_Edge, sweep: gp_Vec) -> bool:
    # The wall support fixes the line or circle. These probes distinguish complementary
    # arcs and match the endpoints even when the file reverses an edge's parameterization.
    curve = BRepAdaptor_Curve(bottom)
    for fraction in (0.0, 0.5, 1.0):
        t = curve.FirstParameter() + fraction * (curve.LastParameter() - curve.FirstParameter())
        point = curve.Value(t).Translated(sweep)
        dist = BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(point).Vertex(), top)
        if not dist.IsDone() or dist.Value() > _LINEAR_MM:
            return False
    return True


def _parallel_rail(edge: TopoDS_Edge, sweep: gp_Vec) -> bool:
    curve = BRepAdaptor_Curve(edge)
    if curve.GetType() != GeomAbs_Line and not ShapeAnalysis_CanonicalRecognition(edge).IsLine(
        _LINEAR_MM,
        gp_Lin(),
    ):
        return False
    delta = gp_Vec(curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter()))
    return min((delta - sweep).Magnitude(), (delta + sweep).Magnitude()) <= _LINEAR_MM


def _same_wall(a: gp_Pln | gp_Cylinder, b: gp_Pln | gp_Cylinder) -> bool:
    # The caller already knows that the two supports share a rail.
    if isinstance(a, gp_Pln) and isinstance(b, gp_Pln):
        return a.Axis().Direction().IsParallel(b.Axis().Direction(), _ANGULAR_RAD)
    if isinstance(a, gp_Cylinder) and isinstance(b, gp_Cylinder):
        return (
            abs(a.Radius() - b.Radius()) <= _LINEAR_MM
            and gp_Lin(a.Axis()).Distance(b.Location()) <= _LINEAR_MM
        )
    return False


def _walls(
    caps: tuple[int, int],
    supports: list[gp_Pln | gp_Cylinder],
    face_edges: list[set[int]],
    edges: TopTools_IndexedMapOfShape,
    sweep: gp_Vec,
) -> list[tuple[TopoDS_Edge, float | None, int]] | None:
    base, lid = caps
    walls = []
    covered = set()
    rails: dict[int, int] = {}
    normal = gp_Dir(sweep)
    for i, support in enumerate(supports):
        if i in caps:
            continue
        axis = support.Axis().Direction()
        aligned = axis.IsNormal if isinstance(support, gp_Pln) else axis.IsParallel
        if not aligned(normal, _ANGULAR_RAD):
            return None
        bottom, top = face_edges[i] & face_edges[base], face_edges[i] & face_edges[lid]
        side_rails = face_edges[i] - bottom - top
        if len(bottom) != 1 or len(top) != 1 or len(side_rails) not in {1, 2}:
            return None
        low, high = bottom.pop(), top.pop()
        covered.update((low, high))
        edge = TopoDS.Edge_s(edges.FindKey(low))
        if not _translated_edge(edge, TopoDS.Edge_s(edges.FindKey(high)), sweep):
            return None
        radius = support.Radius() if isinstance(support, gp_Cylinder) else None
        walls.append((edge, radius, i + 1))
        for rail in side_rails:
            if rail in rails and _same_wall(support, supports[rails[rail]]):
                return None
            if rail not in rails and not _parallel_rail(TopoDS.Edge_s(edges.FindKey(rail)), sweep):
                return None
            rails[rail] = i
    return walls if covered == face_edges[base] | face_edges[lid] else None


def _interior_points(
    edge: TopoDS_Edge,
    radius: float | None,
    size: float,
    remaining: int,
) -> Iterator[gp_Pnt]:
    curve = BRepAdaptor_Curve(edge)
    recognize = ShapeAnalysis_CanonicalRecognition(edge)
    if radius is None:
        valid = recognize.IsLine(_LINEAR_MM, gp_Lin())
        spacing, minimum = size, 1
    else:
        valid = recognize.IsCircle(_LINEAR_MM, gp_Circ())
        spacing, minimum = min(size, math.tau * radius / _MIN_CIRCLE_SEGMENTS), 2
    if not valid:
        msg = "The CAD profile requires straight or circular edges"
        raise ValueError(msg)
    count = max(minimum, GCPnts_AbscissaPoint.Length_s(curve) / spacing)
    if count > remaining:
        msg = "Sampling the CAD boundary would exceed the tetrahedron budget"
        raise ValueError(msg)
    n = math.ceil(count)
    samples = GCPnts_UniformAbscissa(theC=curve, theNbPoints=n + 1)
    if not samples.IsDone() or samples.NbPoints() != n + 1:
        msg = "OpenCASCADE could not sample a CAD profile edge"
        raise ValueError(msg)
    for j in range(2, n + 1):
        yield curve.Value(samples.Parameter(j))


def _sample(
    frame: gp_Ax2,
    walls: list[tuple[TopoDS_Edge, float | None, int]],
    size: float,
    budget: int,
) -> tuple[list[tuple[float, float]], list[tuple[int, int]], list[int]]:
    xy: list[tuple[float, float]] = []
    segments: list[tuple[int, int]] = []
    side_tags: list[int] = []
    vertices = TopTools_IndexedMapOfShape()
    vertex_ids: dict[int, int] = {}

    origin = frame.Location()
    u, v = gp_Vec(frame.XDirection()), gp_Vec(frame.YDirection())

    def add_point(point: gp_Pnt) -> int:
        offset = gp_Vec(origin, point)
        xy.append((offset.Dot(u), offset.Dot(v)))
        return len(xy) - 1

    def endpoint(vertex: TopoDS_Shape) -> int:
        key = vertices.Add(vertex)
        if key not in vertex_ids:
            vertex_ids[key] = add_point(BRep_Tool.Pnt_s(vertex))
        return vertex_ids[key]

    for edge, radius, tag in walls:
        points = _interior_points(edge, radius, size, budget - len(segments))
        chain = [endpoint(TopExp.FirstVertex_s(edge))]
        chain.extend(add_point(point) for point in points)
        chain.append(endpoint(TopExp.LastVertex_s(edge)))
        segments.extend(pairwise(chain))
        side_tags.extend([tag] * (len(chain) - 1))
    degrees = Counter(k for segment in segments for k in segment)
    if len(xy) != len(set(xy)) or set(degrees.values()) != {2}:
        msg = "CAD profile edges must form disjoint closed loops"
        raise ValueError(msg)
    return xy, segments, side_tags


def _prism(
    faces: list[TopoDS_Face],
) -> tuple[
    gp_Ax2,
    list[tuple[TopoDS_Edge, float | None, int]],
    gp_Vec,
    tuple[int, int],
]:
    supports = [_support(face) for face in faces]
    edges = TopTools_IndexedMapOfShape()
    face_edges = [{edges.Add(edge) for edge in _index(face, TopAbs_EDGE)} for face in faces]
    # Every wall must have exactly one edge on each cap. This also excludes blind holes
    # and pockets, whose floor and walls cannot all meet both proposed caps.
    candidates = [
        i
        for i, support in enumerate(supports)
        if isinstance(support, gp_Pln) and len(face_edges[i]) == len(faces) - 2
    ]
    for base, lid in combinations(candidates, 2):
        plane, other = supports[base], supports[lid]
        normal = plane.Axis().Direction()
        if face_edges[base] & face_edges[lid] or not normal.IsParallel(
            other.Axis().Direction(),
            _ANGULAR_RAD,
        ):
            continue
        origin = BRep_Tool.Pnt_s(TopoDS.Vertex_s(_index(faces[base], TopAbs_VERTEX).FindKey(1)))
        opposite = BRep_Tool.Pnt_s(TopoDS.Vertex_s(_index(faces[lid], TopAbs_VERTEX).FindKey(1)))
        height = gp_Vec(origin, opposite).Dot(gp_Vec(normal))
        if abs(height) <= _LINEAR_MM:
            continue
        sweep = gp_Vec(normal) * height
        walls = _walls((base, lid), supports, face_edges, edges, sweep)
        if walls is not None:
            frame = gp_Ax2(origin, gp_Dir(sweep), plane.Position().XDirection())
            return frame, walls, sweep, (base + 1, lid + 1)
    msg = "Expected a right prism with matching caps and one full-height wall per profile edge"
    raise ValueError(msg)


def read_profile(path: Path, size: float, max_tetrahedra: int) -> _Profile:
    """Read one right prism in millimetres and sample its cap, including through holes.

    Returns:
        Origin, right-handed axes U and V, bottom-to-top sweep, local XY points,
        zero-based boundary segments, one-based wall tags per segment, and the two cap tags.

    Raises:
        ValueError: Unsupported file, geometry or sampling budget.
    """
    if not math.isfinite(size) or size <= 0 or max_tetrahedra <= 0:
        msg = "CAD size and tetrahedron budget must be positive and size must be finite"
        raise ValueError(msg)
    frame, walls, sweep, caps = _prism(_solid_faces(_read_shape(path)))
    xy, segments, side_tags = _sample(frame, walls, size, max_tetrahedra)
    return (
        frame.Location().Coord(),
        frame.XDirection().Coord(),
        frame.YDirection().Coord(),
        sweep.Coord(),
        xy,
        segments,
        side_tags,
        caps,
    )


def read_annulus(
    path: Path,
) -> tuple[
    _Vector,
    _Vector,
    _Vector,
    _Vector,
    tuple[float, float],
    tuple[float, float],
    tuple[int, int],
    tuple[int, int],
]:
    """Return the frame, radii, seam angles and imported face tags of a circular tube.

    Raises:
        ValueError: The imported prism has no concentric circular bore.
    """
    frame, walls, sweep, caps = _prism(_solid_faces(_read_shape(path)))
    if len(walls) != _ANNULAR_WALLS or any(radius is None for _, radius, _ in walls):
        msg = "Annular meshing requires two concentric full cylindrical walls"
        raise ValueError(msg)
    u = gp_Vec(frame.XDirection())
    v = gp_Vec(frame.YDirection())
    circles = []
    for edge, _, tag in walls:
        circle = gp_Circ()
        vertex = TopExp.FirstVertex_s(edge)
        if not vertex.IsSame(TopExp.LastVertex_s(edge)) or not ShapeAnalysis_CanonicalRecognition(
            edge,
        ).IsCircle(_LINEAR_MM, circle):
            msg = "Annular meshing requires two complete circular profile edges"
            raise ValueError(msg)
        center = circle.Location()
        spoke = gp_Vec(center, BRep_Tool.Pnt_s(vertex))
        circles.append((circle.Radius(), center, math.atan2(spoke.Dot(v), spoke.Dot(u)), tag))
    inner, outer = sorted(circles, key=itemgetter(0))
    # The structured grid uses one axis. Allow only roundoff at the scale of the
    # section when comparing reconstructed centres, including at a distant origin.
    tolerance = min(_LINEAR_MM, 64 * math.ulp(max(outer[0], *(abs(c) for c in outer[1].Coord()))))
    if inner[1].Distance(outer[1]) > tolerance or inner[0] >= outer[0]:
        msg = "Annular meshing requires concentric circles of distinct radii"
        raise ValueError(msg)
    return (
        outer[1].Coord(),
        u.Coord(),
        v.Coord(),
        sweep.Coord(),
        (inner[0], outer[0]),
        (inner[2], outer[2]),
        (inner[3], outer[3]),
        caps,
    )
