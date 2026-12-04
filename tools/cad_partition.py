# Copyright (c) 2026 Kevin Marchais

"""Experiment with OCC face partitions and a tetrahedral fan inside each visible shell."""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - bound each native CAD worker.
import sys
import tempfile
import time
from functools import partial
from itertools import starmap
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from meshers._cad_import import index_shapes, read_solid  # ruff: ignore[import-private-name] - production CAD import and tag order.
from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Splitter
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.gp import gp_Dir, gp_Pln, gp_Pnt, gp_Trsf
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED, TopAbs_SOLID, TopAbs_VERTEX
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_ListOfShape
from scipy.optimize import linprog

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Sequence

    from numpy.typing import NDArray
    from OCP.TopoDS import TopoDS_Face, TopoDS_Shape, TopoDS_Solid
    from OCP.TopTools import TopTools_IndexedMapOfShape

from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Plane

from benchmarks.cad.metrics import MANIFOLD_INCIDENCE, measure
from demos.solver.cad_tube import solve_tube
from tools.cad_benchmark import CAD, FIXTURES, ROOT, THREADS, _configuration, _digest, _hashes
from tools.cad_corpus import (
    MODELS,
    RELATIVE_DISTANCE_LIMIT,
    RELATIVE_VOLUME_LIMIT,
    _audit,
    _inspect,
    _wheel_files,
)
from tools.cad_fan_quality import centroid_candidate, improve_interface
from tools.cad_notch_visibility import radial_bisectors, trial

TUTORIAL = "tutorials/t20_data.step"
BORE_AXIS = {TUTORIAL: 1, "tube.step": 2}
SEAM_TOL_MM = 1e-6
ANGULAR_DEFLECTION = 0.35
TIMEOUT_SECONDS = 120
REPAIR_SECONDS = 10
REPAIR_ROUNDS = 4
FRAME_DIRECTIONS = 2
FAN = Path(
    os.environ.get("CAD_PARTITION_FAN", ROOT / "target/release/examples/cad_partition_fan"),
).resolve()


def _shift_plane(features: NDArray, coordinate: float, limit: float) -> float:
    offsets = features - coordinate
    clearance = np.abs(offsets).min()
    if SEAM_TOL_MM < clearance < limit:
        # Stay in the same interval between projected features.
        for shift in (-limit, limit):
            moved = offsets - shift
            if np.all(offsets * moved > 0) and np.abs(moved).min() > clearance:
                return coordinate + shift
    return coordinate


def _grid_planes(
    solid: TopoDS_Solid,
    box: NDArray,
    divisions: int,
    shift_trial: bool = False,  # ruff: ignore[boolean-type-hint-positional-argument, boolean-default-value-positional-argument] - positional callback for the plane ablation study.
) -> NDArray:
    grid = np.linspace(box[0], box[1], divisions + 1)
    vertices = [TopoDS.Vertex_s(v) for v in index_shapes(solid, TopAbs_VERTEX)]
    xyz = np.array([BRep_Tool.Pnt_s(v).Coord() for v in vertices])
    tolerance = np.array([BRep_Tool.Tolerance_s(v) for v in vertices])
    if shift_trial:
        extrema = [*xyz]
        for edge in index_shapes(solid, TopAbs_EDGE):
            bounds = Bnd_Box()
            BRepBndLib.AddOptimal_s(edge, bounds, useTriangulation=False, useShapeTolerance=False)
            extrema.extend(np.array(bounds.Get()).reshape(2, 3))
        features = np.array(extrema)
    for axis, coordinates in enumerate(grid.T):
        for i in range(1, divisions):
            distance = np.abs(xyz[:, axis] - coordinates[i])
            candidates = xyz[distance <= tolerance, axis]
            if len(candidates) and np.ptp(candidates) <= SEAM_TOL_MM:
                nearest = candidates[np.argmin(np.abs(candidates - coordinates[i]))]
                if coordinates[i - 1] < nearest < coordinates[i + 1]:
                    coordinates[i] = nearest
            if shift_trial and not len(candidates):
                limit = (box[1, axis] - box[0, axis]) / divisions / 8
                coordinates[i] = _shift_plane(features[:, axis], coordinates[i], limit)
    return grid


def _split(
    solid: TopoDS_Solid,
    faces: list[TopoDS_Face],
    box: NDArray,
    grid: NDArray,
    radial_planes: Sequence[gp_Pln] = (),
) -> tuple[TopoDS_Shape, dict]:
    # The single split makes neighboring pieces share the same OCC face.
    if not len(grid[1:-1]):
        return solid, {face: i for i, face in enumerate(faces, 1)}
    args, planes = TopTools_ListOfShape(), TopTools_ListOfShape()
    args.Append(solid)
    radius = float(np.linalg.norm(box[1] - box[0]))
    center = box.mean(axis=0)
    for axis, direction in enumerate(np.eye(3)):
        for coordinate in grid[1:-1, axis]:
            origin = center.copy()
            origin[axis] = coordinate
            plane = gp_Pln(gp_Pnt(*origin), gp_Dir(*direction))
            planes.Append(BRepBuilderAPI_MakeFace(plane, -radius, radius, -radius, radius).Face())
    for plane in radial_planes:
        planes.Append(
            BRepBuilderAPI_MakeFace(plane, -2 * radius, 2 * radius, -2 * radius, 2 * radius).Face(),
        )
    splitter = BRepAlgoAPI_Splitter()
    splitter.SetArguments(args)
    splitter.SetTools(planes)
    splitter.SetNonDestructive(theFlag=True)
    splitter.SetRunParallel(thFlag=False)
    splitter.Build()
    if not splitter.IsDone():
        msg = "OCC could not partition the solid"
        raise ValueError(msg)
    shape = splitter.Shape()
    return shape, _face_history(splitter, shape, faces)


def _face_history(
    splitter: BRepAlgoAPI_Splitter,
    shape: TopoDS_Shape,
    faces: list[TopoDS_Face],
) -> dict:
    result_faces = index_shapes(shape, TopAbs_FACE)
    labels = {}
    for tag, face in enumerate(faces, 1):
        fragments = list(splitter.Modified(face))
        if result_faces.Contains(face):
            fragments.append(face)
        if not fragments:
            msg = f"OCC lost source face {tag}"
            raise ValueError(msg)
        for piece in fragments:
            key = result_faces.FindIndex(piece)
            if not key or key in labels:
                msg = f"Missing or ambiguous source history for face {tag}"
                raise ValueError(msg)
            labels[key] = tag
    return {result_faces.FindKey(k): v for k, v in labels.items()}


def _triangulation(  # ruff: ignore[too-many-arguments,too-many-positional-arguments,complex-structure] - one traversal maps local mesh IDs to the partition topology.
    face: TopoDS_Face,
    number: int,
    edge_ids: TopTools_IndexedMapOfShape,
    vertex_ids: TopTools_IndexedMapOfShape,
    nodes: dict,
    xyz: list,
) -> NDArray:
    loc = TopLoc_Location()
    tri = BRep_Tool.Triangulation_s(face, loc)
    if tri is None:
        msg = "OCC face has no triangulation"
        raise ValueError(msg)
    keys = [(TopAbs_FACE, number, i) for i in range(tri.NbNodes())]
    edges = TopExp_Explorer(face, TopAbs_EDGE)
    while edges.More():
        edge = TopoDS.Edge_s(edges.Current())
        edges.Next()
        polygon = BRep_Tool.PolygonOnTriangulation_s(edge, tri, loc)
        if polygon is None or BRep_Tool.Degenerated_s(edge):
            msg = "Missing or degenerate edge polygon"
            raise ValueError(msg)
        first = vertex_ids.FindIndex(TopExp.FirstVertex_s(edge))
        last = vertex_ids.FindIndex(TopExp.LastVertex_s(edge))
        edge_id = edge_ids.FindIndex(edge)
        for i in range(1, polygon.NbNodes() + 1):
            if i == 1:
                key = (TopAbs_VERTEX, first)
            elif i == polygon.NbNodes():
                key = (TopAbs_VERTEX, last)
            else:
                key = (TopAbs_EDGE, edge_id, i)
            node = polygon.Node(i) - 1
            if keys[node][0] != TopAbs_FACE and keys[node] != key:
                msg = "Inconsistent vertex identity at an OCC edge"
                raise ValueError(msg)
            keys[node] = key
    ids = []
    for i, key in enumerate(keys, 1):
        p = tri.Node(i).Transformed(loc.Transformation()).Coord()
        if key not in nodes:
            nodes[key] = len(xyz)
            xyz.append(p)
        elif max(abs(a - b) for a, b in zip(xyz[nodes[key]], p, strict=True)) > SEAM_TOL_MM:
            msg = "OCC coordinates disagree on a shared edge or vertex"
            raise ValueError(msg)
        ids.append(nodes[key])
    triangles = np.array([tri.Triangle(i).Get() for i in range(1, tri.NbTriangles() + 1)])
    return np.array(ids)[triangles - 1]


def _anchor(points: NDArray, shell: NDArray) -> tuple[NDArray, float]:
    a, b, c = points[shell].transpose(1, 0, 2)
    normals = np.cross(b - a, c - a)
    lengths = np.linalg.norm(normals, axis=1)
    if np.any(lengths == 0):
        msg = "Zero-area triangle on the partition shell"
        raise ValueError(msg)
    normals /= lengths[:, None]
    origin = a.mean(axis=0)
    offsets = np.einsum("ij,ij->i", a - origin, normals)
    # Maximize the minimum signed altitude to the oriented facets.
    opt = linprog(
        [0, 0, 0, -1],
        A_ub=np.column_stack((normals, np.ones(len(shell)))),
        b_ub=offsets,
        bounds=(None, None),
        method="highs-ds",
        options={"threads": 1},
    )
    if not opt.success:
        msg = f"Kernel LP failed with status {opt.status}"
        raise ValueError(msg)
    altitude = float(np.min(offsets - normals @ opt.x[:3]))
    if altitude <= SEAM_TOL_MM:
        msg = f"Empty or unresolved visibility kernel, best altitude {altitude:.9g} mm"
        raise ValueError(msg)
    return opt.x[:3] + origin, altitude


def _cell(grid: NDArray, anchor: NDArray, vertices: NDArray) -> tuple:
    cell = np.array([
        np.searchsorted(coords, a, side="right") - 1
        for coords, a in zip(grid.T, anchor, strict=True)
    ])
    if np.any(cell < 0) or np.any(cell >= len(grid) - 1):
        msg = "Shell anchor outside partition grid"
        raise ValueError(msg)
    axes = np.arange(3)
    lo, hi = grid[cell, axes], grid[cell + 1, axes]
    overshoot = np.maximum(lo - vertices.min(axis=(0, 1)), vertices.max(axis=(0, 1)) - hi)
    if overshoot.max() > SEAM_TOL_MM:
        axis = "xyz"[int(np.argmax(overshoot))]
        msg = f"The shell crosses its {axis} cell bound by {overshoot.max():.9g} mm"
        raise ValueError(msg)
    return tuple(cell)


def _tetrahedra(points: NDArray, cells: list[dict]) -> NDArray:
    request = json.dumps({"points": points.tolist(), "cells": cells}, allow_nan=False)
    proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed research executable and JSON on stdin.
        [FAN],
        input=request,
        text=True,
        capture_output=True,
        check=False,
        timeout=TIMEOUT_SECONDS,
    )
    if proc.returncode:
        msg = f"Rust fan rejected the partition: {proc.stderr.strip()}"
        raise ValueError(msg)
    return np.array(json.loads(proc.stdout), dtype=np.int64)


def _tessellate(shape: TopoDS_Shape, history: dict, deflection: float) -> tuple:
    tess = BRepMesh_IncrementalMesh(
        shape,
        deflection,
        isRelative=False,
        theAngDeflection=ANGULAR_DEFLECTION,
        isInParallel=False,
    )
    if not tess.IsDone():
        msg = "OCC triangulation failed"
        raise ValueError(msg)
    face_ids = index_shapes(shape, TopAbs_FACE)
    edge_ids = index_shapes(shape, TopAbs_EDGE)
    vertex_ids = index_shapes(shape, TopAbs_VERTEX)
    xyz, nodes, facets = [], {}, []
    tags = np.zeros(len(face_ids), dtype=int)
    for face, tag in history.items():
        tags[face_ids.FindIndex(face) - 1] = tag
    for i, face in enumerate(face_ids):
        facets.append(_triangulation(TopoDS.Face_s(face), i, edge_ids, vertex_ids, nodes, xyz))

    return face_ids, facets, tags, np.array(xyz)


def _cad_bounds(piece: TopoDS_Solid) -> NDArray:
    bounds = Bnd_Box()
    BRepBndLib.AddOptimal_s(piece, bounds, useTriangulation=False, useShapeTolerance=True)
    return np.array(bounds.Get()).reshape(2, 3)


def _cad_clearance(first: TopoDS_Solid, second: TopoDS_Solid) -> dict:
    lower, upper = _cad_bounds(first)
    other_lower, other_upper = _cad_bounds(second)
    gap = float(np.maximum(lower - other_upper, other_lower - upper).max())
    result = {"cad_box_gap_lower_bound_mm": gap}
    if gap <= SEAM_TOL_MM:
        distance = BRepExtrema_DistShapeShape(first, second)
        result["cad_gap_mm"] = (
            distance.Value() if distance.IsDone() and not distance.InnerSolution() else None
        )
    return result


def _partition_frame(solid: TopoDS_Solid) -> tuple[NDArray, NDArray, NDArray]:
    """Resolve the signs and repeated inertia moments using ordered CAD vertices.

    Returns:
        Center, orthonormal basis and principal moments of the solid.

    Raises:
        ValueError: The CAD vertices do not determine a complete frame.
    """
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, props, Eps=1e-10, OnlyClosed=True)
    center = np.array(props.CentreOfMass().Coord())
    inertia = props.MatrixOfInertia()
    moments, axes = np.linalg.eigh([[inertia.Value(i, j) for j in (1, 2, 3)] for i in (1, 2, 3)])
    offsets = (
        np.array([
            BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)).Coord() for v in index_shapes(solid, TopAbs_VERTEX)
        ])
        - center
    )
    basis = []
    groups = np.split(np.arange(3), np.where(np.diff(moments) > moments[-1] * 1e-7)[0] + 1)
    for group in sorted(groups, key=len):
        space = axes[:, group]
        projector = space @ space.T
        for _ in group:
            projected = offsets @ projector
            lengths = np.linalg.norm(projected, axis=1)
            candidates = np.flatnonzero(lengths > np.linalg.norm(offsets, axis=1).max() * 1e-7)
            if not len(candidates):
                msg = "CAD vertices do not resolve the partition frame"
                raise ValueError(msg)
            direction = projected[candidates[0]] / lengths[candidates[0]]
            basis.append(direction)
            projector -= np.outer(direction, direction)
            if len(basis) == FRAME_DIRECTIONS:
                basis.append(np.cross(*basis))
                return center, np.array(basis), moments
    msg = "Incomplete partition frame"
    raise ValueError(msg)


def _place(
    solid: TopoDS_Solid,
    faces: list[TopoDS_Face],
    center: NDArray,
    axes: NDArray,
) -> tuple[TopoDS_Solid, list[TopoDS_Face]]:
    transform = gp_Trsf()
    transform.SetValues(*np.column_stack((axes, -axes @ center)).ravel())
    location = TopLoc_Location(transform)
    return TopoDS.Solid_s(solid.Moved(location)), [
        TopoDS.Face_s(face.Moved(location)) for face in faces
    ]


def _check_incidence(counts: NDArray, tags: NDArray, message: str) -> None:
    if not np.all(counts == np.where(tags, 1, MANIFOLD_INCIDENCE)):
        raise ValueError(message)


def _oriented_facets(
    piece: TopoDS_Shape,
    face_ids: TopTools_IndexedMapOfShape,
    facets: list[NDArray],
) -> Iterator[tuple[int, NDArray]]:
    for face in index_shapes(piece, TopAbs_FACE):
        i = face_ids.FindIndex(face) - 1
        tri = facets[i]
        yield i, tri[:, (0, 2, 1)] if face.Orientation() == TopAbs_REVERSED else tri


def _repair_radial(  # ruff: ignore[too-many-arguments, too-many-locals] - repeat the same CAD split with additional bisectors.
    resplit: Callable[[Sequence[gp_Pln]], tuple[TopoDS_Shape, dict]],
    shape: TopoDS_Shape,
    history: dict,
    radial_planes: list[gp_Pln],
    *,
    deflection: float,
    row: dict,
    start: float,
) -> tuple[TopoDS_Shape, dict, list[gp_Pln]]:
    additions = {}
    seed_planes = radial_planes
    initial_count = len(index_shapes(shape, TopAbs_SOLID))
    rounds = row["visibility_rounds"] = []
    while True:
        pieces = index_shapes(shape, TopAbs_SOLID)
        if len(pieces) > initial_count + 96 or time.perf_counter() - start > REPAIR_SECONDS:
            msg = f"Iterative partition budget exceeded at {len(pieces)} pieces"
            raise ValueError(msg)
        ids, facets, tags, xyz = _tessellate(shape, history, deflection)
        counts = np.zeros(len(ids), dtype=int)
        previous = len(radial_planes)
        failures = []
        for number, piece in enumerate(pieces, 1):
            shell = []
            for i, triangles in _oriented_facets(piece, ids, facets):
                counts[i] += 1
                shell.append(triangles)
            try:
                _anchor(xyz, np.vstack(shell))
            except ValueError as exc:
                if "visibility kernel" not in str(exc):
                    raise
                failures.append([number, str(exc)])
                radial_bisectors(piece, additions)
        _check_incidence(counts, tags, "Iterative split incidence mismatch")
        rounds.append({
            "pieces": len(pieces),
            "planes": previous,
            "shared": int(sum(counts == MANIFOLD_INCIDENCE)),
            "rejections": failures,
        })
        if not failures:
            break
        radial_planes = [*seed_planes, *additions.values()]
        if (
            len(radial_planes) == previous
            or len(rounds) >= REPAIR_ROUNDS
            or time.perf_counter() - start >= REPAIR_SECONDS
        ):
            failure = ValueError("Iterative radial repair stalled or exceeded budget")
            failure.trial = rounds
            raise failure
        shape, history = resplit(radial_planes)
    return shape, history, radial_planes


def _generate(  # ruff: ignore[too-many-arguments] - independent trial switches and output diagnostics.
    path: Path,
    cad: dict,
    divisions: int,
    deflection: float,
    row: dict,
    *,
    centroid_trial: bool = False,
    normal_trial: bool = False,
    flip_trial: bool = False,
    shift_trial: bool = False,
    frame_trial: bool = False,
    placement: tuple[NDArray, NDArray] | None = None,
    notch_trial: bool = False,
    radial_trial: bool = False,
    iterative_trial: bool = False,
) -> tuple[NDArray, NDArray, NDArray, NDArray]:
    start = time.perf_counter()
    solid, faces = read_solid(path)
    box = np.array(cad["bounding_box_mm"])
    if placement is not None:
        solid, faces = _place(solid, faces, *placement)
        box = _cad_bounds(solid)
    if frame_trial:
        center, axes, moments = _partition_frame(solid)
        solid, faces = _place(solid, faces, center, axes)
        box = _cad_bounds(solid)
        row["frame"] = {
            "center": center.tolist(),
            "axes": axes.tolist(),
            "moments": moments.tolist(),
        }
    grid = _grid_planes(solid, box, divisions, shift_trial)
    if shift_trial:
        row["grid_planes_mm"] = grid.tolist()
    shape, history = _split(solid, faces, box, grid)
    radial_planes = []
    if radial_trial:
        radial_planes = radial_bisectors(shape)
        shape, history = _split(solid, faces, box, grid, radial_planes)
        row["radial_planes"] = len(radial_planes)
    if iterative_trial:
        shape, history, radial_planes = _repair_radial(
            partial(_split, solid, faces, box, grid),
            shape,
            history,
            radial_planes,
            deflection=deflection,
            row=row,
            start=start,
        )
    xyz, cells, skin, boundary_tags = _fan_mesh(
        shape,
        history,
        grid,
        deflection,
        row,
        radial_planes=radial_planes,
        start=start,
        centroid_trial=centroid_trial,
        normal_trial=normal_trial,
        flip_trial=flip_trial,
        notch_trial=notch_trial,
        radial_trial=radial_trial,
    )
    if frame_trial:
        xyz = xyz @ axes + center
    if placement is not None:
        xyz = xyz @ placement[1] + placement[0]
    return xyz, cells, skin, boundary_tags


def _fan_cell(
    grid: NDArray,
    anchor: NDArray,
    triangles: NDArray,
    radial_planes: list[gp_Pln],
) -> tuple:
    cell = _cell(grid, anchor, triangles)
    for plane in radial_planes:
        normal = np.array(plane.Axis().Direction().Coord())
        origin = np.array(plane.Location().Coord())
        side = np.sign((anchor - origin) @ normal)
        if np.min((triangles - origin) @ normal * side) < -SEAM_TOL_MM:
            msg = "Fan crosses radial partition plane"
            raise ValueError(msg)
        cell += (int(side),)
    return cell


def _piece_anchor(
    points: NDArray,
    shell: NDArray,
    row: dict,
    *,
    centroid_trial: bool,
    normal_trial: bool,
) -> tuple[NDArray, float, float]:
    anchor_start = time.perf_counter()
    anchor, altitude = _anchor(points, shell)
    if centroid_trial or normal_trial:
        anchor, altitude, decision = centroid_candidate(
            points,
            shell,
            anchor,
            altitude,
            SEAM_TOL_MM,
            normal_trial=normal_trial,
        )
        decisions = row.setdefault(
            "normal_decisions" if normal_trial else "centroid_decisions",
            {},
        )
        decisions[decision] = decisions.get(decision, 0) + 1
    return anchor, altitude, time.perf_counter() - anchor_start


def _check_neighbors(
    piece: TopoDS_Solid,
    vertices: NDArray,
    cell: tuple,
    occupied: dict,
) -> list[dict]:
    checks = []
    lower, upper = vertices.min(axis=0), vertices.max(axis=0)
    for other, other_lower, other_upper in occupied.get(cell, []):
        gap = float(np.maximum(lower - other_upper, other_lower - upper).max())
        clearance = _cad_clearance(piece, other)
        cad_gap = clearance.get("cad_gap_mm", clearance["cad_box_gap_lower_bound_mm"])
        if gap <= SEAM_TOL_MM or cad_gap is None or cad_gap <= SEAM_TOL_MM:
            msg = (
                f"Unable to certify disjoint pieces in cell {tuple(map(int, cell))}: "
                f"CAD distance {cad_gap} mm, fan box gap {gap:.9g} mm"
            )
            raise ValueError(msg)
        checks.append({
            "cell": list(map(int, cell)),
            **clearance,
            "fan_box_gap_mm": gap,
        })
    occupied.setdefault(cell, []).append((piece, lower, upper))
    return checks


def _fan_mesh(  # ruff: ignore[too-many-arguments, too-many-locals, too-many-statements] - collect timing and topology for the same tessellation.
    shape: TopoDS_Shape,
    history: dict,
    grid: NDArray,
    deflection: float,
    row: dict,
    *,
    radial_planes: list[gp_Pln],
    start: float,
    centroid_trial: bool,
    normal_trial: bool,
    flip_trial: bool,
    notch_trial: bool,
    radial_trial: bool,
) -> tuple[NDArray, NDArray, NDArray, NDArray]:
    pieces = index_shapes(shape, TopAbs_SOLID)
    row["pieces"] = len(pieces)
    row["import_and_split_seconds"] = time.perf_counter() - start
    tess_start = time.perf_counter()
    face_ids, facets, tags, points = _tessellate(shape, history, deflection)
    row["tessellate_seconds"] = time.perf_counter() - tess_start
    if flip_trial:
        row["interface_flips"] = sum(
            improve_interface(points, tri)
            for face, tri, tag in zip(face_ids, facets, tags, strict=True)
            if not tag and BRepAdaptor_Surface(TopoDS.Face_s(face)).GetType() == GeomAbs_Plane
        )
    anchor_seconds = 0.0
    anchors, cells, skin, boundary_tags, altitudes = [], [], [], [], []
    row["partition_triangles"] = sum(len(f) for f in facets)
    occupied = {}
    pair_checks = []
    counts = np.zeros(len(face_ids), dtype=int)
    rejected = []
    for piece_number, piece in enumerate(pieces, 1):
        shell = []
        for i, tri in _oriented_facets(piece, face_ids, facets):
            counts[i] += 1
            shell.append(tri)
            if tags[i]:
                skin.append(tri)
                boundary_tags.append(np.full(len(tri), tags[i]))
        shell = np.vstack(shell)
        try:
            anchor, altitude, elapsed = _piece_anchor(
                points,
                shell,
                row,
                centroid_trial=centroid_trial,
                normal_trial=normal_trial,
            )
            anchor_seconds += elapsed
            cell = _fan_cell(grid, anchor, points[shell], radial_planes)
        except ValueError as exc:
            msg = f"Piece {piece_number}/{len(pieces)}: {exc}"
            if radial_trial:
                rejected.append(msg)
                continue
            failure = ValueError(msg)
            if notch_trial and "visibility kernel" in str(exc):
                failure.trial = trial(piece, history, deflection)
            raise failure from exc
        vertices = np.vstack((points[np.unique(shell)], anchor))
        pair_checks.extend(_check_neighbors(piece, vertices, cell, occupied))
        cells.append({"anchor": anchor.tolist(), "shell": shell.tolist()})
        anchors.append(anchor)
        altitudes.append(altitude)
    _check_incidence(counts, tags, "CAD face history disagrees with partition interface incidence")
    if radial_trial:
        row["incidence_checked_faces"] = len(counts)
        row["shared_faces"] = int(np.count_nonzero(counts == MANIFOLD_INCIDENCE))
    if rejected:
        failure = ValueError(f"{len(rejected)}/{len(pieces)} radial pieces rejected")
        failure.trial = {
            "rejections": rejected,
            "pieces": len(pieces),
            "planes": len(radial_planes),
            "accepted": len(altitudes),
            "incidence_checked_faces": len(counts),
            "shared_faces": row["shared_faces"],
            "elapsed_seconds": time.perf_counter() - start,
        }
        raise failure
    row["anchor_seconds"] = anchor_seconds
    row["cooccupied_cell_pairs"] = pair_checks
    row["minimum_kernel_altitude_mm"] = min(altitudes)
    xyz = np.vstack((points, anchors))
    return xyz, _tetrahedra(points, cells), np.vstack(skin), np.concatenate(boundary_tags)


def _face_adjacency(
    path: Path,
    skin: NDArray,
    tags: NDArray,
    *,
    allow_cavities: bool = False,
) -> dict:
    solid, faces = read_solid(path, allow_cavities=allow_cavities)
    edges = index_shapes(solid, TopAbs_EDGE)
    neighbors = [set() for _ in edges]
    for tag, face in enumerate(faces, 1):
        for edge in index_shapes(face, TopAbs_EDGE):
            neighbors[edges.FindIndex(edge) - 1].add(tag)
    expected = {tuple(sorted(pair)) for pair in neighbors if len(pair) > 1}
    tri_edges = np.sort(skin[:, [(0, 1), (1, 2), (2, 0)]].reshape(-1, 2), axis=1)
    _, inverse, counts = np.unique(tri_edges, axis=0, return_inverse=True, return_counts=True)
    if np.any(counts != MANIFOLD_INCIDENCE):
        return {"match": False, "reason": "Nonmanifold boundary edges"}
    order = np.argsort(inverse, kind="stable")
    incident = np.sort(tags[order // 3].reshape(-1, 2), axis=1)
    observed = {tuple(map(int, pair)) for pair in incident if pair[0] != pair[1]}
    return {
        "match": observed == expected,
        "source_pairs": len(expected),
        "missing": sorted(expected - observed),
        "unexpected": sorted(observed - expected),
    }


def _mesh_clearance(points: NDArray, surface: NDArray, axis: int) -> float:
    # Project the *triangles*, including their interiors, onto the transverse plane.
    # The distance to the origin gives clearance along the complete bore axis.
    p = np.delete(points[surface], axis, axis=2)
    q = np.roll(p, -1, axis=1)
    e = q - p
    denom = np.sum(e * e, axis=2)
    t = np.divide(-np.sum(p * e, axis=2), denom, out=np.zeros_like(denom), where=denom > 0)
    closest = p + np.clip(t, 0, 1)[:, :, None] * e
    mesh_clear = float(np.min(np.linalg.norm(closest, axis=2)))
    cross = p[:, :, 0] * q[:, :, 1] - p[:, :, 1] * q[:, :, 0]
    inside = np.all(cross > 0, axis=1) | np.all(cross < 0, axis=1)
    if np.any(inside):
        mesh_clear = 0.0
    return mesh_clear


def _bore(  # ruff: ignore[too-many-arguments, too-many-positional-arguments] - geometry, independent CAD reference and optional placement.
    path: Path,
    box: NDArray,
    axis: int,
    points: NDArray,
    surface: NDArray,
    placement: tuple[NDArray, NDArray] | None = None,
) -> dict:
    mesh_clear = _mesh_clearance(points, surface, axis)
    endpoints = np.zeros((2, 3))
    endpoints[:, axis] = box[:, axis] + [-1.0, 1.0]
    if placement is not None:
        origin, frame = placement
        endpoints = endpoints @ frame.T + origin
    line = BRepBuilderAPI_MakeEdge(*starmap(gp_Pnt, endpoints)).Edge()
    solid, _ = read_solid(path)
    distance = BRepExtrema_DistShapeShape(line, solid)
    if not distance.IsDone():
        msg = "OCC could not measure bore clearance"
        raise ValueError(msg)
    return {
        "axis": "xyz"[axis],
        "occ_clearance_mm": distance.Value(),
        "mesh_clearance_mm": mesh_clear,
    }


def _check_geometry(path: Path, cad: dict, arrays: tuple, row: dict) -> None:
    row.update(_audit(path, cad, arrays))
    row["face_adjacency"] = _face_adjacency(path, arrays[2], arrays[3])
    if not row["face_adjacency"]["match"]:
        row["status"] = "face_adjacency_mismatch"
    row["bore"] = _bore(
        path,
        np.array(cad["bounding_box_mm"]),
        BORE_AXIS[row["case"]],
        arrays[0],
        arrays[2],
    )
    bore = row["bore"]
    if (
        bore["mesh_clearance_mm"] <= 0
        or abs(bore["mesh_clearance_mm"] - bore["occ_clearance_mm"]) > row["boundary_limit_mm"]
    ):
        row["status"] = "bore_mismatch"
    if row["case"] == "tube.step":
        analytic = measure("tube", *arrays)
        row["analytic_holdout"] = {
            k: analytic[k]
            for k in (
                "valid",
                "all_faces_present",
                "mislabelled_triangles",
                "relative_volume_error",
                "two_sided_max_mm",
            )
        }
        if (
            not analytic["valid"]
            or analytic["two_sided_max_mm"] > row["boundary_limit_mm"]
            or analytic["relative_volume_error"] > RELATIVE_VOLUME_LIMIT
        ):
            row["status"] = "analytic_mismatch"
        if row["status"] == "ok":
            try:
                row["tube_pressure"] = solve_tube(*arrays)
            except (ValueError, RuntimeError) as exc:
                row["tube_pressure"] = {"accepted": False, "reason": str(exc)}


def _worker(case: str, divisions: int, output: Path, mesh_dir: Path | None) -> None:
    paths, _ = _wheel_files()
    paths["tube.step"] = FIXTURES / "tube.step"
    path = paths[case]
    expected = MODELS.get(case, _hashes()["tube.step"])
    if _digest(path) != expected:
        msg = "Input hash mismatch"
        raise ValueError(msg)
    inspected = time.perf_counter()
    cad = _inspect(path)
    inspect_seconds = time.perf_counter() - inspected
    if not cad["eligible"]:
        msg = "Expected one valid closed OCC solid"
        raise ValueError(msg)
    deflection = cad["max_extent_mm"] / 500
    row = {
        "case": case,
        "sha256": expected,
        "divisions": divisions,
        "linear_deflection_mm": deflection,
        "input_inspection_seconds": inspect_seconds,
        "reference_volume_mm3": cad["occ_signed_volumes_mm3"][0],
        "boundary_limit_mm": cad["max_extent_mm"] * RELATIVE_DISTANCE_LIMIT,
    }
    part = None
    if os.getenv("PUEUE_WORKER_ID"):
        from pueue_progress import Job  # ruff: ignore[import-outside-top-level] - available on queue hosts.

        part = Job().part(f"{case} {divisions}")
        part.update(0.05, "Partition the imported solid", divisions=divisions, force=True)
    start = time.perf_counter()
    try:
        arrays = _generate(path, cad, divisions, deflection, row)
    except (ValueError, RuntimeError) as exc:
        row.update(status="rejected", reason=str(exc))
    row["import_to_attempt_seconds"] = time.perf_counter() - start
    row["inspection_and_generation_seconds"] = row["import_to_attempt_seconds"] + inspect_seconds
    if "status" not in row:
        if part:
            part.update(0.5, "Audit tagged tetrahedra", tetrahedra=len(arrays[1]), force=True)
        _check_geometry(path, cad, arrays, row)
        if mesh_dir and row["status"] == "ok":
            mesh_dir.mkdir(exist_ok=True, parents=True)
            exported = mesh_dir / f"{path.stem}-{divisions}.npz"
            with tempfile.TemporaryDirectory(dir=mesh_dir) as tmp:
                archive = Path(tmp) / exported.name
                np.savez_compressed(
                    archive,
                    points=arrays[0],
                    tetrahedra=arrays[1],
                    surface=arrays[2],
                    boundary_tags=arrays[3],
                )
                row["archive"] = {"name": exported.name, "sha256": _digest(archive)}
                archive.replace(exported)
    row["total_seconds"] = time.perf_counter() - start
    if sys.platform.startswith("linux"):
        import resource  # ruff: ignore[import-outside-top-level] - Linux reports both high-water marks in KiB.

        row["worker_peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
        row["child_peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024
    output.write_text(json.dumps(row, allow_nan=False), encoding="utf-8")


def _run(case: str, divisions: int, mesh_dir: Path | None) -> dict:
    with tempfile.TemporaryDirectory() as folder:
        result = Path(folder) / "row.json"
        command = [
            sys.executable,
            "-m",
            "tools.cad_partition",
            "_worker",
            case,
            str(divisions),
            str(result),
            str(mesh_dir.resolve()) if mesh_dir else "",
        ]
        try:
            proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed module and validated case list.
                command,
                cwd=ROOT,
                env={**os.environ, **THREADS},
                text=True,
                errors="replace",
                capture_output=True,
                check=False,
                timeout=TIMEOUT_SECONDS,
            )
        except subprocess.TimeoutExpired:
            return {"status": "timeout", "timeout_seconds": TIMEOUT_SECONDS}
        if proc.returncode:
            lines = proc.stderr.strip().splitlines()
            return {
                "status": "error",
                "reason": lines[-1] if lines else "Native worker exited",
                "exit_code": proc.returncode,
            }
        return json.loads(result.read_text(encoding="utf-8"))


def main() -> None:
    """Run the pinned STEP experiment and save the result after each partition."""
    if sys.argv[1:2] == ["_worker"]:
        _worker(
            sys.argv[2],
            int(sys.argv[3]),
            Path(sys.argv[4]),
            Path(sys.argv[5]) if sys.argv[5] else None,
        )
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs="+", choices=list(BORE_AXIS), default=list(BORE_AXIS))
    parser.add_argument(
        "--divisions",
        type=int,
        nargs="+",
        choices=range(1, 9),
        default=[1, 2, 3, 4],
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mesh-dir", type=Path)
    args = parser.parse_args()
    if not FAN.is_file():
        parser.error("Build the cad_partition_fan Cargo example or set CAD_PARTITION_FAN")

    cases = [(case, div) for case in args.case for div in args.divisions]
    config = _configuration()
    config = {
        k: config[k]
        for k in (
            "utc",
            "hardware",
            "python",
            "versions",
            "git_head",
            "installed_meshers_sha256",
            "thread_environment",
        )
    }
    config["source_sha256"] = {
        str(p.relative_to(ROOT)): _digest(p)
        for p in (
            Path(__file__).resolve(),
            ROOT / "tools/cad_corpus.py",
            ROOT / "tools/cad_benchmark.py",
            ROOT / "demos/solver/cad_tube.py",
            ROOT / "crates/meshers-core/examples/cad_partition_fan.rs",
            CAD / "metrics.py",
            CAD / "corpus/SHA256SUMS",
            FIXTURES / "SHA256SUMS",
        )
    }
    config["fan_binary_sha256"] = _digest(FAN)
    result = {
        "configuration": config,
        "settings": {
            "angular_deflection_rad": ANGULAR_DEFLECTION,
            "seam_tolerance_mm": SEAM_TOL_MM,
            "worker_timeout_seconds": TIMEOUT_SECONDS,
            "linear_deflection_fraction_of_max_extent": 1 / 500,
            "relative_volume_limit": RELATIVE_VOLUME_LIMIT,
            "distance_limit_fraction_of_max_extent": RELATIVE_DISTANCE_LIMIT,
        },
        "runs": [],
    }
    job_context = contextlib.nullcontext()
    if os.getenv("PUEUE_WORKER_ID"):
        from pueue_progress import Job  # ruff: ignore[import-outside-top-level] - queue hosts only.

        job_context = Job(parts=[f"{case} {div}" for case, div in cases])
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with job_context as job:
        for case, div in cases:
            label = f"{case} {div}"
            with job.part(label) if job else contextlib.nullcontext() as part:
                if part:
                    part.update(0, "Import the STEP solid", divisions=div, force=True)
                row = {"case": case, "divisions": div, **_run(case, div, args.mesh_dir)}
                result["runs"].append(row)
                temp = args.output.with_suffix(".tmp")
                temp.write_text(
                    json.dumps(result, indent=2, allow_nan=False) + "\n",
                    encoding="utf-8",
                )
                temp.replace(args.output)
                if job:
                    job.result(
                        label,
                        accepted=int(row["status"] == "ok"),
                        pieces=row.get("pieces", 0),
                    )


if __name__ == "__main__":
    main()
