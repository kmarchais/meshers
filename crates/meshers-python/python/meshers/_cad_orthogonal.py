# Copyright (c) 2026 Kevin Marchais

"""Mesh planar rectilinear solids with a conforming Cartesian Tet4 grid."""

from __future__ import annotations

import math
from itertools import product
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.GeomAbs import GeomAbs_Line, GeomAbs_Plane
from OCP.gp import gp_Pnt
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_IN, TopAbs_OUT, TopAbs_REVERSED, TopAbs_VERTEX
from OCP.TopoDS import TopoDS

from . import _meshers
from ._cad_hex_grid import _cell_metrics
from ._cad_import import LINEAR_MM, index_shapes, read_solid, straight_size_ratio
from .mesh import Mesh

if TYPE_CHECKING:
    from pathlib import Path

    from OCP.TopoDS import TopoDS_Face, TopoDS_Solid

_ANGULAR_TOL = 1e-8
_TETS_PER_BOX = 6
_METRIC_BATCH = 65_536
_MAX_MACRO_BOXES = 100_000
_FACE_BITS = np.iinfo(np.uint32).bits
# Freudenthal split in the same order as the mapped grid, with positive
# winding in the right-handed CAD frame. Corners are binary (i, j, k).
_CORNERS = np.array(list(product((0, 1), repeat=3)))
_BOX_TETS = _CORNERS[
    [[0, 4, 6, 7], [0, 5, 4, 7], [0, 6, 2, 7], [0, 2, 3, 7], [0, 1, 5, 7], [0, 3, 1, 7]]
]


def _vertices(shape: TopoDS_Face | TopoDS_Solid) -> np.ndarray:
    return np.array([
        BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)).Coord() for v in index_shapes(shape, TopAbs_VERTEX)
    ])


def _frame(faces: list[TopoDS_Face]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    normals = []
    for face in faces:
        surface = BRepAdaptor_Surface(face)
        if surface.GetType() != GeomAbs_Plane:
            msg = "Orthogonal meshing requires planar faces"
            raise ValueError(msg)
        normal = np.array(surface.Plane().Axis().Direction().Coord())
        normals.append(-normal if face.Orientation() == TopAbs_REVERSED else normal)
    normals = np.asarray(normals)
    u = normals[0]
    perpendicular = normals[abs(normals @ u) <= _ANGULAR_TOL]
    if not len(perpendicular):
        msg = "Orthogonal meshing requires three perpendicular face directions"
        raise ValueError(msg)
    v = perpendicular[0] - (perpendicular[0] @ u) * u
    v /= np.linalg.norm(v)
    frame = np.array([u, v, np.cross(u, v)])
    direction = normals @ frame.T
    axes = np.argmax(abs(direction), axis=1)
    signs = np.sign(direction[np.arange(len(faces)), axes]).astype(int)
    if len(set(axes)) != len(frame) or np.any(
        np.linalg.norm(normals - signs[:, None] * frame[axes], axis=1) > _ANGULAR_TOL,
    ):
        msg = "Orthogonal meshing requires three perpendicular face directions"
        raise ValueError(msg)
    return frame, axes, signs


def _levels(values: np.ndarray) -> np.ndarray:
    ordered = np.sort(values)
    starts = np.r_[0, np.flatnonzero(np.diff(ordered) > LINEAR_MM) + 1]
    stops = np.r_[starts[1:] - 1, len(ordered) - 1]
    if np.any(ordered[stops] - ordered[starts] > LINEAR_MM):
        msg = "Ambiguous coordinate planes in the orthogonal CAD grid"
        raise ValueError(msg)
    return (ordered[starts] + ordered[stops]) / 2


def _structured_geometry(
    solid: TopoDS_Solid,
    faces: list[TopoDS_Face],
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray], dict[tuple[int, int, int], list[int]]]:
    frame, axes, signs = _frame(faces)
    xyz = _vertices(solid)
    origin = xyz[0]
    planes = [_levels(values) for values in ((xyz - origin) @ frame.T).T]
    for edge in index_shapes(solid, TopAbs_EDGE):
        curve = BRepAdaptor_Curve(TopoDS.Edge_s(edge))
        if curve.GetType() != GeomAbs_Line:
            msg = "Orthogonal meshing requires straight trim edges"
            raise ValueError(msg)
        delta = curve.Value(curve.LastParameter()).XYZ() - curve.Value(curve.FirstParameter()).XYZ()
        if np.count_nonzero(abs(frame @ delta.Coord()) > LINEAR_MM) != 1:
            msg = "Orthogonal meshing requires axis-aligned trim edges"
            raise ValueError(msg)
    groups: dict[tuple[int, int, int], list[int]] = {}
    for tag, (face, axis, sign) in enumerate(zip(faces, axes, signs, strict=True)):
        vertices = (_vertices(face) - origin) @ frame[axis]
        plane = int(np.argmin(abs(planes[axis] - vertices[0])))
        if np.any(abs(vertices - planes[axis][plane]) > LINEAR_MM):
            msg = "A planar CAD face does not match an orthogonal grid plane"
            raise ValueError(msg)
        groups.setdefault((axis, plane, sign), []).append(tag)
    return origin, frame, planes, groups


def _occupied(
    solid: TopoDS_Solid,
    planes: list[np.ndarray],
    origin: np.ndarray,
    frame: np.ndarray,
) -> dict[tuple[int, ...], tuple[float, ...]]:
    if math.prod(len(line) - 1 for line in planes) > _MAX_MACRO_BOXES:
        msg = "Orthogonal meshing supports at most 100,000 boxes between CAD planes"
        raise ValueError(msg)
    centers = [(line[:-1] + line[1:]) / 2 for line in planes]
    classifier = BRepClass3d_SolidClassifier(solid)
    active = {}
    for box in product(*(range(len(line)) for line in centers)):
        center = tuple(line[i] for line, i in zip(centers, box, strict=True))
        classifier.Perform(gp_Pnt(*(center @ frame + origin)), LINEAR_MM)
        state = classifier.State()
        if state == TopAbs_IN:
            active[box] = center
        elif state != TopAbs_OUT:
            msg = "Could not classify an orthogonal CAD box away from the boundary"
            raise ValueError(msg)
    if not active:
        msg = "No occupied boxes in the orthogonal CAD grid"
        raise ValueError(msg)
    return active


def _patches(  # ruff: ignore[too-many-arguments] - trim coverage and labels.
    active: dict[tuple[int, ...], tuple[float, ...]],
    planes: list[np.ndarray],
    origin: np.ndarray,
    frame: np.ndarray,
    faces: list[TopoDS_Face],
    *,
    groups: dict[tuple[int, int, int], list[int]],
) -> dict[tuple[int, ...], list[tuple[int, int, int]]]:
    patches = {}
    areas = np.zeros(len(faces))
    for box, midpoint in active.items():
        exposed = []
        widths = [line[i + 1] - line[i] for line, i in zip(planes, box, strict=True)]
        for axis, side in product(range(3), (-1, 1)):
            neighbor = list(box)
            neighbor[axis] += side
            if tuple(neighbor) in active:
                continue
            plane = box[axis] + int(side > 0)
            center = np.array(midpoint)
            center[axis] = planes[axis][plane]
            point = gp_Pnt(*(center @ frame + origin))
            tags = []
            for tag in groups.get((axis, plane, side), ()):
                state = BRepClass_FaceClassifier(faces[tag], point, LINEAR_MM).State()
                if state != TopAbs_OUT:
                    tags.append((tag, state))
            if len(tags) != 1 or tags[0][1] != TopAbs_IN:
                msg = "Every exposed orthogonal grid patch must match one trimmed CAD face"
                raise _meshers.MeshingError(msg)
            tag = tags[0][0]
            exposed.append((axis, side, tag))
            areas[tag] += math.prod(width for i, width in enumerate(widths) if i != axis)
        patches[box] = exposed
    for face, area in zip(faces, areas, strict=True):
        properties = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face, properties)
        if not area > 0 or not math.isclose(area, properties.Mass(), rel_tol=1e-7):
            msg = "Orthogonal grid does not cover every imported CAD face"
            raise _meshers.MeshingError(msg)
    return patches


def _subdivide(
    planes: list[np.ndarray],
    active: dict[tuple[int, ...], tuple[float, ...]],
    size: float,
    budget: int,
) -> tuple[list[np.ndarray], list[np.ndarray]]:
    ratios = [[straight_size_ratio(float(w), size) for w in np.diff(line)] for line in planes]
    limit = budget // _TETS_PER_BOX
    if any(ratio > limit for line in ratios for ratio in line):
        msg = "Orthogonal grid exceeds max_tetrahedra"
        raise ValueError(msg)
    counts = [[max(1, math.ceil(ratio)) for ratio in line] for line in ratios]
    boxes = sum(math.prod(line[i] for line, i in zip(counts, box, strict=True)) for box in active)
    if boxes > limit:
        msg = "Orthogonal grid exceeds max_tetrahedra"
        raise ValueError(msg)
    offsets = [np.array([0, *np.cumsum(line)], dtype=np.int64) for line in counts]
    if math.prod(int(line[-1]) + 1 for line in offsets) > np.iinfo(np.intp).max:
        msg = "Orthogonal grid cannot be indexed on this platform"
        raise ValueError(msg)
    coordinates = [
        np.r_[
            np.concatenate([
                np.linspace(a, b, count, endpoint=False)
                for a, b, count in zip(line[:-1], line[1:], steps, strict=True)
            ]),
            line[-1],
        ]
        for line, steps in zip(planes, counts, strict=True)
    ]
    return coordinates, offsets


def _triangles(ids: np.ndarray, axis: int, side: int) -> np.ndarray:
    grid = ids.take(0 if side < 0 else -1, axis=axis)
    if side != (-1) ** axis:
        grid = grid.T
    lo, hi = grid[:-1, :-1], grid[1:, 1:]
    return np.concatenate((
        np.column_stack((lo.ravel(), grid[1:, :-1].ravel(), hi.ravel())),
        np.column_stack((lo.ravel(), hi.ravel(), grid[:-1, 1:].ravel())),
    ))


def _grid_metrics(points: np.ndarray, cells: np.ndarray) -> dict[str, float]:
    volume = 0.0
    minimum_quality = math.inf
    for start in range(0, len(cells), _METRIC_BATCH):
        det, edges2 = _cell_metrics(points, cells[start : start + _METRIC_BATCH])
        if np.any(~np.isfinite(det) | (det <= 0)):
            msg = "Orthogonal grid produced a degenerate or inverted tetrahedron"
            raise _meshers.MeshingError(msg)
        volume += float(det.sum() / 6)
        quality = np.sqrt(432) * det / edges2**1.5
        minimum_quality = min(minimum_quality, float(quality.min()))
    return {"volume": volume, "minimum_mmg_quality": minimum_quality}


def _grid_mesh(  # ruff: ignore[too-many-arguments, too-many-locals] - connectivity and boundary data.
    coordinates: list[np.ndarray],
    offsets: list[np.ndarray],
    patches: dict[tuple[int, ...], list[tuple[int, int, int]]],
    origin: np.ndarray,
    frame: np.ndarray,
    *,
    face_count: int,
) -> Mesh:
    shape = tuple(len(line) for line in coordinates)

    def points(keys: np.ndarray) -> np.ndarray:
        local = np.column_stack([
            line[indices]
            for line, indices in zip(coordinates, np.unravel_index(keys, shape), strict=True)
        ])
        return np.einsum("ni,ij->nj", local, frame) + origin

    keys, tets, surface, tags = [], [], [], []
    start = 0
    # Number each box locally for the cube split, then merge exact structured node IDs.
    for box, boundary in patches.items():
        lattice = [
            np.arange(line[i], line[i + 1] + 1) for line, i in zip(offsets, box, strict=True)
        ]
        grid = np.ravel_multi_index(np.ix_(*lattice), shape)
        ids = np.arange(grid.size, dtype=np.int64).reshape(grid.shape)
        base = ids[:-1, :-1, :-1].ravel()
        strides = np.array(ids.strides) // ids.itemsize
        corners = _BOX_TETS @ strides
        cells = (base[None, :, None] + corners[:, None, :] + start).reshape(-1, 4)
        keys.append(grid.ravel())
        tets.append(cells)
        for axis, side, tag in boundary:
            triangles = _triangles(ids, axis, side)
            surface.append(triangles + start)
            tags.append(np.full(len(triangles), tag + 1, dtype=np.uint32))
        start += grid.size

    node_keys, remap = np.unique(np.concatenate(keys), return_inverse=True)
    boundary = remap[np.concatenate(surface)]
    labels = np.concatenate(tags)
    masks = np.zeros(len(node_keys), dtype=np.uint32)
    np.bitwise_or.at(masks, boundary.ravel(), np.repeat(np.uint32(1) << (labels - 1), 3))
    xyz = points(node_keys)
    cells = remap[np.concatenate(tets)]
    return Mesh(
        xyz,
        cells,
        boundary,
        labels,
        tuple(np.empty((0, 2), dtype=np.int64) for _ in range(3)),
        {
            **_grid_metrics(xyz, cells),
            "occupied_macro_boxes": len(patches),
        },
        constraint_masks=masks,
        constraint_names=tuple(f"face{i + 1}" for i in range(face_count)),
        constraint_face_tags=tuple(range(1, face_count + 1)),
    )


def mesh_orthogonal(  # ruff: ignore[too-many-locals] - CAD import and grid diagnostics.
    path: Path,
    size: float,
    max_tetrahedra: int,
) -> Mesh:
    """Partition a rectilinear BRep, including closed cavities, along its CAD planes.

    Returns:
        Positive Tet4 cells with one-based CAD face tags.

    Raises:
        ValueError: The CAD geometry or the requested subdivision is unsupported.
        MeshingError: The mesh fails a volume, orientation or face coverage check.
    """
    start = perf_counter()
    solid, faces = read_solid(path, allow_cavities=True)
    if not 0 < len(faces) <= _FACE_BITS:
        msg = "Orthogonal meshing supports at most 32 CAD faces"
        raise ValueError(msg)
    origin, frame, planes, groups = _structured_geometry(solid, faces)
    active = _occupied(solid, planes, origin, frame)
    coordinates, offsets = _subdivide(planes, active, size, max_tetrahedra)
    patches = _patches(active, planes, origin, frame, faces, groups=groups)
    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, properties, OnlyClosed=True)
    cad_volume = properties.Mass()
    imported = perf_counter()
    mesh = _grid_mesh(coordinates, offsets, patches, origin, frame, face_count=len(faces))
    if not cad_volume > 0 or not math.isclose(mesh.diagnostics["volume"], cad_volume, rel_tol=1e-7):
        msg = "Signed mesh volume disagrees with the orthogonal CAD solid"
        raise _meshers.MeshingError(msg)
    mesh.diagnostics.update(
        backend="cad-orthogonal",
        cad_import_seconds=imported - start,
        cad_volume=cad_volume,
    )
    return mesh
