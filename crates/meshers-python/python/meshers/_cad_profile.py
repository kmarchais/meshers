# Copyright (c) 2026 Kevin Marchais

"""Extract a planar cross section and its face labels from a prism."""

from __future__ import annotations

import math
from collections import Counter
from itertools import combinations, pairwise, product
from operator import itemgetter
from typing import TYPE_CHECKING

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape, BRepExtrema_IsOnEdge
from OCP.BRepTools import BRepTools, BRepTools_WireExplorer
from OCP.GCPnts import GCPnts_AbscissaPoint, GCPnts_UniformAbscissa
from OCP.GeomAbs import GeomAbs_Cylinder, GeomAbs_Line, GeomAbs_Plane
from OCP.gp import gp_Ax2, gp_Circ, gp_Cylinder, gp_Dir, gp_Lin, gp_Pln, gp_Vec
from OCP.ShapeAnalysis import ShapeAnalysis_CanonicalRecognition
from OCP.TopAbs import TopAbs_EDGE, TopAbs_VERTEX, TopAbs_WIRE
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape

from ._cad_import import LINEAR_MM, circle_angle, index_shapes, read_solid, straight_size_ratio

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path

    from OCP.gp import gp_Pnt
    from OCP.TopoDS import TopoDS_Edge, TopoDS_Face, TopoDS_Shape, TopoDS_Vertex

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
_ANGULAR_RAD = 1e-9
_ANNULAR_WALLS = 2


def _support(face: TopoDS_Face) -> gp_Pln | gp_Cylinder:
    surface = BRepAdaptor_Surface(face)
    if surface.GetType() == GeomAbs_Plane:
        return surface.Plane()
    if surface.GetType() == GeomAbs_Cylinder:
        return surface.Cylinder()
    # IGES can represent the same wall as a trimmed surface of revolution or extrusion.
    recognize = ShapeAnalysis_CanonicalRecognition(face)
    plane, cylinder = gp_Pln(), gp_Cylinder()
    if recognize.IsPlane(LINEAR_MM, plane):
        return plane
    if recognize.IsCylinder(LINEAR_MM, cylinder):
        return cylinder
    msg = "A prism requires planar caps and planar or cylindrical walls"
    raise ValueError(msg)


def _translated_edge(bottom: TopoDS_Edge, top: TopoDS_Edge, sweep: gp_Vec) -> bool:
    # The wall support fixes the line or circle. These probes distinguish complementary
    # arcs and match the endpoints even when the file reverses an edge's parameterization.
    curve = BRepAdaptor_Curve(bottom)
    for fraction in (0.0, 0.5, 1.0):
        t = curve.FirstParameter() + fraction * (curve.LastParameter() - curve.FirstParameter())
        point = curve.Value(t).Translated(sweep)
        dist = BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(point).Vertex(), top)
        if not dist.IsDone() or dist.Value() > LINEAR_MM:
            return False
    return True


def _parallel_rail(edge: TopoDS_Edge, sweep: gp_Vec) -> bool:
    curve = BRepAdaptor_Curve(edge)
    if curve.GetType() != GeomAbs_Line and not ShapeAnalysis_CanonicalRecognition(edge).IsLine(
        LINEAR_MM,
        gp_Lin(),
    ):
        return False
    delta = gp_Vec(curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter()))
    return min((delta - sweep).Magnitude(), (delta + sweep).Magnitude()) <= LINEAR_MM


def _same_wall(a: gp_Pln | gp_Cylinder, b: gp_Pln | gp_Cylinder) -> bool:
    # The caller already knows that the two supports share a rail.
    if isinstance(a, gp_Pln) and isinstance(b, gp_Pln):
        return a.Axis().Direction().IsParallel(b.Axis().Direction(), _ANGULAR_RAD)
    if isinstance(a, gp_Cylinder) and isinstance(b, gp_Cylinder):
        return (
            abs(a.Radius() - b.Radius()) <= LINEAR_MM
            and gp_Lin(a.Axis()).Distance(b.Location()) <= LINEAR_MM
        )
    return False


def _walls(  # ruff: ignore[too-many-arguments] - shared right and oblique wall checks.
    caps: tuple[int, int],
    supports: list[gp_Pln | gp_Cylinder],
    face_edges: list[set[int]],
    edges: TopTools_IndexedMapOfShape,
    sweep: gp_Vec,
    *,
    slanted: bool,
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
        # IGES rounds planes and rail endpoints independently.
        matches = (
            abs(gp_Vec(axis).Dot(sweep)) <= LINEAR_MM
            if slanted
            else aligned(
                normal,
                _ANGULAR_RAD,
            )
        )
        if not matches:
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
        walls.append((edge, support.Radius() if isinstance(support, gp_Cylinder) else None, i + 1))
        for rail in side_rails:
            if rail in rails and _same_wall(support, supports[rails[rail]]):
                return None
            if rail not in rails and not _parallel_rail(TopoDS.Edge_s(edges.FindKey(rail)), sweep):
                return None
            rails[rail] = i
    return walls if covered == face_edges[base] | face_edges[lid] else None


def _graded_points(  # ruff: ignore[too-many-arguments] - sizing ramp and sampling budget.
    curve: BRepAdaptor_Curve,
    length: float,
    size: float,
    ends: tuple[float, float],
    remaining: int,
    *,
    growth: float,
) -> Iterator[gp_Pnt]:
    """Distribute samples along a straight trim between two rim junctions.

    Yields:
        Interior points at graded arc-length intervals along the trim.

    Raises:
        ValueError: Sampling exceeds the budget or Open CASCADE cannot locate a point.
    """
    # Integrate 1/h along each linear ramp and invert it at equal intervals.
    a, b = ends
    if min(a, b) <= 0:
        msg = "Sampling the CAD boundary would exceed the tetrahedron budget"
        raise ValueError(msg)
    # When the requested size changes by less than sqrt(eps) relative across
    # the whole trim, use the smaller endpoint spacing throughout. Recovering a
    # ramp length by subtracting nearly equal spacings can reverse two samples.
    if growth * length <= math.sqrt(math.ulp(1.0)) * min(a, b):
        a = b = min(a, b)
        size = a
    peak = min(size, (a + b + growth * length) / 2, a + growth * length, b + growth * length)
    a, b = min(a, peak), min(b, peak)
    left, right = math.log(peak / a) / growth, math.log(peak / b) / growth
    plateau = max(0.0, length - (peak - a) / growth - (peak - b) / growth)
    total = left + plateau / peak + right
    if not math.isfinite(total) or total > remaining:
        msg = "Sampling the CAD boundary would exceed the tetrahedron budget"
        raise ValueError(msg)
    count = max(1, math.ceil(total))
    for j in range(1, count):
        t = total * j / count
        if t < left:
            distance = a * math.expm1(t * growth) / growth
        elif total - t < right:
            distance = length - b * math.expm1((total - t) * growth) / growth
        else:
            distance = (peak - a) / growth + (t - left) * peak
        # A recognized straight trim can have nonuniform B-spline parameters.
        point = GCPnts_AbscissaPoint(curve, distance, curve.FirstParameter())
        if not point.IsDone():
            msg = "OpenCASCADE could not sample a graded straight edge"
            raise ValueError(msg)
        yield curve.Value(point.Parameter())


def _ligament_parameters(
    walls: list[tuple[TopoDS_Edge, float | None, int]],
    size: float,
) -> dict[int, list[float]]:
    # Preserve the closest points of disjoint circular rims within one bulk interval.
    rings = []
    for edge, radius, tag in walls:
        circle = gp_Circ()
        if (
            radius is not None
            and TopExp.FirstVertex_s(edge).IsSame(TopExp.LastVertex_s(edge))
            and ShapeAnalysis_CanonicalRecognition(edge).IsCircle(LINEAR_MM, circle)
        ):
            rings.append((circle.Location().X() - circle.Radius(), circle, edge, tag))
    rings.sort(key=itemgetter(0))
    parameters: dict[int, list[float]] = {}
    for i, (_, a, edge_a, tag_a) in enumerate(rings):
        for j in range(i + 1, len(rings)):
            left, b, edge_b, tag_b = rings[j]
            if left > a.Location().X() + a.Radius() + size + LINEAR_MM:
                break
            gap = a.Location().Distance(b.Location()) - a.Radius() - b.Radius()
            if not LINEAR_MM < gap < size:
                continue
            # A circular IGES trim can have nonuniform spline parameters.
            # Locate the two witnesses on the imported edges themselves.
            closest = BRepExtrema_DistShapeShape(edge_a, edge_b)
            if closest.IsDone() and closest.NbSolution() == 1:
                if closest.SupportTypeShape1(1) == BRepExtrema_IsOnEdge:
                    parameters.setdefault(tag_a, []).extend(closest.ParOnEdgeS1(1))
                if closest.SupportTypeShape2(1) == BRepExtrema_IsOnEdge:
                    parameters.setdefault(tag_b, []).extend(closest.ParOnEdgeS2(1))
    return parameters


def _ligament_points(
    edge: TopoDS_Edge,
    anchors: list[float],
    spacing: float,
    remaining: int,
) -> Iterator[gp_Pnt]:
    curve = BRepAdaptor_Curve(edge)
    first, last = curve.FirstParameter(), curve.LastParameter()
    cuts = [first]
    # Keep fixed seams and avoid a short chord between neighboring witnesses.
    for t in sorted(anchors):
        left = GCPnts_AbscissaPoint.Length_s(curve, cuts[-1], t)
        right = GCPnts_AbscissaPoint.Length_s(curve, t, last)
        if min(left, right) >= max(LINEAR_MM, spacing / 2):
            cuts.append(t)
    for lo, hi in pairwise([*cuts, last]):
        length = GCPnts_AbscissaPoint.Length_s(curve, lo, hi)
        count = length / spacing if spacing else math.inf
        if count > remaining:
            msg = "Sampling the CAD boundary would exceed the tetrahedron budget"
            raise ValueError(msg)
        intervals = math.ceil(count)
        remaining -= intervals
        if lo != first:
            yield curve.Value(lo)
        samples = GCPnts_UniformAbscissa(theC=curve, theNbPoints=intervals + 1, theU1=lo, theU2=hi)
        if not samples.IsDone() or samples.NbPoints() != intervals + 1:
            msg = "OpenCASCADE could not sample a circular rim between ligament points"
            raise ValueError(msg)
        for j in range(2, intervals + 1):
            yield curve.Value(samples.Parameter(j))


def _interior_points(  # ruff: ignore[too-many-arguments] - optional endpoint spacing on graded straight trims.
    edge: TopoDS_Edge,
    radius: float | None,
    size: float,
    remaining: int,
    chord_tolerance: float | None,
    *,
    end_sizes: tuple[float, float] | None = None,
    growth: float = 0.5,
) -> Iterator[gp_Pnt]:
    curve = BRepAdaptor_Curve(edge)
    recognize = ShapeAnalysis_CanonicalRecognition(edge)
    if radius is None:
        valid = recognize.IsLine(LINEAR_MM, gp_Lin())
        spacing, minimum = size, 1
    else:
        valid = recognize.IsCircle(LINEAR_MM, gp_Circ())
        arc_spacing = radius * circle_angle(radius, chord_tolerance)
        spacing, minimum = min(size, arc_spacing), 2
    if not valid:
        msg = "The CAD profile requires straight or circular edges"
        raise ValueError(msg)
    length = GCPnts_AbscissaPoint.Length_s(curve)
    if end_sizes is not None and min(end_sizes) < size:
        yield from _graded_points(curve, length, size, end_sizes, remaining, growth=growth)
        return
    if radius is None:
        count = max(1, straight_size_ratio(length, size))
    else:
        count = max(minimum, length / spacing) if spacing else math.inf
        if chord_tolerance is None and spacing < size and math.isfinite(count):
            # Exchange roundoff can put a semicircle a few ULPs above 12 default intervals.
            count = max(minimum, length / size, count - 8 * math.ulp(count))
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


def _rim_sizes(
    walls: list[tuple[TopoDS_Edge, float | None, int]],
    vertices: TopTools_IndexedMapOfShape,
    size: float,
    chord_tolerance: float | None,
) -> dict[int, float]:
    end_sizes: dict[int, float] = {}
    for edge, radius, _ in walls:
        if radius is not None:
            arc_size = min(size, radius * circle_angle(radius, chord_tolerance))
            for vertex in (TopExp.FirstVertex_s(edge), TopExp.LastVertex_s(edge)):
                key = vertices.Add(vertex)
                end_sizes[key] = min(end_sizes.get(key, size), arc_size)
    return end_sizes


def _reentrant_vertices(
    cap: TopoDS_Face,
    walls: list[tuple[TopoDS_Edge, float | None, int]],
) -> list[TopoDS_Vertex]:
    # The sign of a turn relative to its own polygon normal is independent of
    # cap placement and wire traversal direction. Holes reverse the material side.
    if any(radius is not None for _, radius, _ in walls):
        msg = "Reentrant sizing requires a polygonal prism cap"
        raise ValueError(msg)
    outer = BRepTools.OuterWire_s(cap)
    tips = []
    for shape in index_shapes(cap, TopAbs_WIRE):
        wire = TopoDS.Wire_s(shape)
        explorer = BRepTools_WireExplorer(wire, cap)
        loop = []
        while explorer.More():
            loop.append(explorer.CurrentVertex())
            explorer.Next()
        if len(loop) != len(index_shapes(wire, TopAbs_EDGE)) or not loop:
            msg = "Corner sizing requires a closed polygonal CAD wire"
            raise ValueError(msg)
        xyz = np.array([BRep_Tool.Pnt_s(v).Coord() for v in loop])
        xyz -= xyz[0].copy()
        edges = np.roll(xyz, -1, axis=0) - xyz
        normal = np.cross(xyz, edges).sum(axis=0)
        if not wire.IsSame(outer):
            normal = -normal
        previous = np.roll(edges, 1, axis=0)
        turns = np.cross(previous, edges) @ normal
        scale = (
            np.linalg.norm(previous, axis=1)
            * np.linalg.norm(edges, axis=1)
            * np.linalg.norm(normal)
        )
        tips.extend(
            v for v, reflex in zip(loop, turns < -_ANGULAR_RAD * scale, strict=True) if reflex
        )
    return tips


def _sample(  # ruff: ignore[too-many-arguments, too-many-locals] - project each labeled trim into the cap frame.
    frame: gp_Ax2,
    walls: list[tuple[TopoDS_Edge, float | None, int]],
    size: float,
    budget: int,
    chord_tolerance: float | None,
    *,
    graded: bool = False,
    cap: TopoDS_Face,
    corner_sizing: tuple[float, float, list[int]] | None = None,
    growth: float | None = None,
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

    end_sizes = _rim_sizes(walls, vertices, size, chord_tolerance) if graded else {}
    anchors = _ligament_parameters(walls, size) if growth is not None else {}
    tips = []
    if corner_sizing is not None:
        spacing, growth, _ = corner_sizing
        tips = _reentrant_vertices(cap, walls)
        end_sizes.update({vertices.Add(v): spacing for v in tips})
    for edge, radius, tag in walls:
        lo = TopExp.FirstVertex_s(edge)
        hi = TopExp.LastVertex_s(edge)
        ends = None
        if end_sizes and radius is None:
            ends = (
                end_sizes.get(vertices.FindIndex(lo), size),
                end_sizes.get(vertices.FindIndex(hi), size),
            )
        if tag in anchors and radius is not None:
            spacing = min(size, radius * circle_angle(radius, chord_tolerance))
            points = _ligament_points(edge, anchors[tag], spacing, budget - len(segments))
        else:
            points = _interior_points(
                edge,
                radius,
                size,
                budget - len(segments),
                chord_tolerance,
                end_sizes=ends,
                growth=0.5 if growth is None else growth,
            )
        chain = [endpoint(lo)]
        chain.extend(add_point(point) for point in points)
        chain.append(endpoint(hi))
        segments.extend(pairwise(chain))
        side_tags.extend([tag] * (len(chain) - 1))
    degrees = Counter(k for segment in segments for k in segment)
    if len(xy) != len(set(xy)) or set(degrees.values()) != {2}:
        msg = "CAD profile edges must form disjoint closed loops"
        raise ValueError(msg)
    if corner_sizing is not None:
        corner_sizing[2].extend(vertex_ids[vertices.FindIndex(v)] for v in tips)
    return xy, segments, side_tags


def _slanted_sweep(
    edges: TopTools_IndexedMapOfShape,
    rims: set[int],
    perpendicular: gp_Vec,
) -> gp_Vec | None:
    # For a translated cap pair, every edge off the caps is a full-height rail.
    # One rail supplies the candidate vector. _walls checks all the others.
    rail = next((i for i in range(1, edges.Extent() + 1) if i not in rims), None)
    if rail is None:
        return None
    curve = BRepAdaptor_Curve(TopoDS.Edge_s(edges.FindKey(rail)))
    sweep = gp_Vec(curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter()))
    axis = gp_Vec(gp_Dir(perpendicular))
    if sweep.Dot(axis) < 0:
        sweep.Reverse()
    return sweep if abs((sweep - perpendicular).Dot(axis)) <= LINEAR_MM else None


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
    face_edges = [{edges.Add(edge) for edge in index_shapes(face, TopAbs_EDGE)} for face in faces]
    # Every wall must have exactly one edge on each cap. This also excludes blind holes
    # and pockets, whose floor and walls cannot all meet both proposed caps.
    candidates = [
        i
        for i, support in enumerate(supports)
        if isinstance(support, gp_Pln) and len(face_edges[i]) == len(faces) - 2
    ]
    # Keep the original cap choice and frame whenever a right sweep is possible.
    # Slanted sweeps are supported only with planar walls and straight trims.
    slanted_options = (False, True) if all(isinstance(s, gp_Pln) for s in supports) else (False,)
    for slanted, (base, lid) in product(slanted_options, combinations(candidates, 2)):
        plane = supports[base]
        normal = plane.Axis().Direction()
        if face_edges[base] & face_edges[lid] or not normal.IsParallel(
            supports[lid].Axis().Direction(),
            _ANGULAR_RAD,
        ):
            continue
        origin = BRep_Tool.Pnt_s(
            TopoDS.Vertex_s(index_shapes(faces[base], TopAbs_VERTEX).FindKey(1)),
        )
        opposite = BRep_Tool.Pnt_s(
            TopoDS.Vertex_s(index_shapes(faces[lid], TopAbs_VERTEX).FindKey(1)),
        )
        height = gp_Vec(origin, opposite).Dot(gp_Vec(normal))
        if abs(height) <= LINEAR_MM:
            continue
        perpendicular = gp_Vec(normal) * height
        sweep = (
            _slanted_sweep(edges, face_edges[base] | face_edges[lid], perpendicular)
            if slanted
            else perpendicular
        )
        if sweep is None:
            continue
        walls = _walls((base, lid), supports, face_edges, edges, sweep, slanted=slanted)
        if walls is not None:
            frame = gp_Ax2(origin, gp_Dir(perpendicular), plane.Position().XDirection())
            return frame, walls, sweep, (base + 1, lid + 1)
    msg = "Expected a prism with matching caps and one full-height wall per profile edge"
    raise ValueError(msg)


def read_profile(
    path: Path,
    size: float,
    max_tetrahedra: int,
    chord_tolerance: float | None = None,
    *,
    cylinders: list[tuple[int, _Vector, float]] | None = None,
) -> _Profile:
    """Return the sampled cap and its frame and face tags."""
    profile, _ = read_prism(path, size, max_tetrahedra, chord_tolerance, cylinders=cylinders)
    return profile


def read_prism(  # ruff: ignore[too-many-arguments] - prism sampling controls.
    path: Path,
    size: float,
    max_tetrahedra: int,
    chord_tolerance: float | None = None,
    *,
    axial_layers: int | None = None,
    graded_planar_tags: list[int] | None = None,
    rim_growth: float | None = None,
    corner_sizing: tuple[float, float, list[int]] | None = None,
    cylinders: list[tuple[int, _Vector, float]] | None = None,
) -> tuple[_Profile, int]:
    """Read one prism in millimetres and sample its cap, including through holes.

    Returns:
        Sampled profile with CAD face tags, and the layer count used for its budget.

    Raises:
        ValueError: Unsupported file, geometry or sampling budget.
    """
    if not math.isfinite(size) or size <= 0 or max_tetrahedra <= 0:
        msg = "CAD size and tetrahedron budget must be positive and size must be finite"
        raise ValueError(msg)
    _, faces = read_solid(path)
    frame, walls, sweep, caps = _prism(faces)
    if graded_planar_tags is not None:
        graded_planar_tags.extend(tag for _, radius, tag in walls if radius is None)
    if cylinders is not None:
        for edge, radius, tag in walls:
            if radius is None:
                continue
            circle = gp_Circ()
            if not ShapeAnalysis_CanonicalRecognition(edge).IsCircle(LINEAR_MM, circle):
                msg = "Quadratic prism walls require circular rims"
                raise ValueError(msg)
            wall = _support(faces[tag - 1])
            if abs(circle.Radius() - radius) > LINEAR_MM or (
                gp_Lin(wall.Axis()).Distance(circle.Location()) > LINEAR_MM
            ):
                msg = "Quadratic prism rim and wall must share a cylinder"
                raise ValueError(msg)
            cylinders.append((tag, circle.Location().Coord(), radius))
    ratio = (
        axial_layers if axial_layers is not None else straight_size_ratio(sweep.Magnitude(), size)
    )
    if ratio > max_tetrahedra // 3:
        msg = "Requested layer count exceeds the tetrahedron budget"
        raise ValueError(msg)
    # A polygon with b boundary points needs at least b - 2 triangles per cap.
    layers = max(1, math.ceil(ratio))
    budget = max_tetrahedra // (3 * layers) + 2
    xy, segments, side_tags = _sample(
        frame,
        walls,
        size,
        budget,
        chord_tolerance,
        graded=graded_planar_tags is not None,
        cap=faces[caps[0] - 1],
        corner_sizing=corner_sizing,
        growth=rim_growth,
    )
    return (
        frame.Location().Coord(),
        frame.XDirection().Coord(),
        frame.YDirection().Coord(),
        sweep.Coord(),
        xy,
        segments,
        side_tags,
        caps,
    ), layers


def _rim(
    edge: TopoDS_Edge,
    tag: int,
    u: gp_Vec,
    v: gp_Vec,
) -> tuple[float, gp_Pnt, float, int, float]:
    circle = gp_Circ()
    recognition = ShapeAnalysis_CanonicalRecognition(edge)
    if not TopExp.FirstVertex_s(edge).IsSame(TopExp.LastVertex_s(edge)) or not recognition.IsCircle(
        LINEAR_MM,
        circle,
    ):
        msg = "Annular meshing requires two complete circular profile edges"
        raise ValueError(msg)
    center = circle.Location()
    spoke = gp_Vec(center, BRep_Tool.Pnt_s(TopExp.FirstVertex_s(edge)))
    return (
        circle.Radius(),
        center,
        math.atan2(spoke.Dot(v), spoke.Dot(u)),
        tag,
        recognition.GetGap(),
    )


def _annular_rails(
    faces: list[TopoDS_Face],
    wall_tags: tuple[int, int],
    caps: tuple[int, int],
) -> tuple[tuple[_Vector, ...], ...]:
    rails = []
    for tag in wall_tags:
        vertices = index_shapes(faces[tag - 1], TopAbs_VERTEX)
        endpoints = []
        for cap in caps:
            (vertex,) = (
                v for v in index_shapes(faces[cap - 1], TopAbs_VERTEX) if vertices.Contains(v)
            )
            endpoints.append(BRep_Tool.Pnt_s(TopoDS.Vertex_s(vertex)).Coord())
        rails.append(tuple(endpoints))
    return tuple(rails)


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
    tuple[tuple[_Vector, ...], ...],
]:
    """Return the frame, radii, seam angles and imported face tags of a circular tube.

    Raises:
        ValueError: The imported prism has no concentric circular bore.
    """
    _, faces = read_solid(path)
    frame, walls, sweep, caps = _prism(faces)
    if len(walls) != _ANNULAR_WALLS or any(radius is None for _, radius, _ in walls):
        msg = "Annular meshing requires two concentric full cylindrical walls"
        raise ValueError(msg)
    u = gp_Vec(frame.XDirection())
    v = gp_Vec(frame.YDirection())
    circles = [_rim(edge, tag, u, v) for edge, _, tag in walls]
    inner, outer = sorted(circles, key=itemgetter(0))
    # Independent circle fits can shift both centres. Credit their measured gaps
    # up to one extra roundoff allowance so poor fits cannot mask eccentricity.
    roundoff = 64 * math.ulp(max(outer[0], *(abs(c) for c in outer[1].Coord())))
    tolerance = min(LINEAR_MM, roundoff + min(roundoff, inner[4] + outer[4]))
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
        _annular_rails(faces, (inner[3], outer[3]), caps),
    )
