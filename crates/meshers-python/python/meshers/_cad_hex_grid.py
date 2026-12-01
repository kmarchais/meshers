# Copyright (c) 2026 Kevin Marchais

"""Split a trilinearly mapped hexahedral grid into conforming Tet4 cells."""

import math
from itertools import combinations, permutations, product

import numpy as np

from . import _meshers
from ._cad_import import LINEAR_MM
from .mesh import Mesh

_CORNERS, _FACES, _QUAD_VERTICES = 8, 6, 4


def _corners(
    xyz: np.ndarray,
    origins: np.ndarray,
    normals: np.ndarray,
) -> tuple[np.ndarray, list[tuple[int, int]]]:
    incident = [
        abs((xyz - origin) @ n) <= LINEAR_MM for origin, n in zip(origins, normals, strict=True)
    ]
    if (
        len(xyz) != _CORNERS
        or len(incident) != _FACES
        or any(mask.sum() != _QUAD_VERTICES for mask in incident)
    ):
        msg = "Mapped grid requires six quadrilateral faces and eight corners"
        raise ValueError(msg)
    pairs = [(i, j) for i, j in combinations(range(6), 2) if not (incident[i] & incident[j]).any()]
    if sorted(tag for pair in pairs for tag in pair) != list(range(6)):
        msg = "Expected three disjoint opposite face pairs"
        raise ValueError(msg)
    corners = np.empty((2, 2, 2, 3))
    for corner in product(range(2), repeat=3):
        a, b, c = (incident[pair[side]] for pair, side in zip(pairs, corner, strict=True))
        shared = a & b & c
        if shared.sum() != 1:
            msg = "Expected a unique vertex at each mapped grid corner"
            raise ValueError(msg)
        corners[corner] = xyz[shared][0]

    return corners, pairs


def _grid(
    corners: np.ndarray,
    size: float,
    budget: int,
) -> tuple[np.ndarray, np.ndarray, list[int]]:
    # Size each axis by the mean length of its four CAD edges.
    counts = []
    for axis in range(3):
        ratio = float(np.linalg.norm(np.diff(corners, axis=axis), axis=-1).mean()) / size
        if not ratio <= budget:
            msg = "Mapped grid exceeds the tetrahedron budget"
            raise ValueError(msg)
        counts.append(max(1, math.ceil(ratio)))
    if 6 * math.prod(counts) > budget:
        msg = "Mapped grid exceeds the tetrahedron budget"
        raise ValueError(msg)
    weights = []
    for count in counts:
        t = np.linspace(0, 1, count + 1)
        weights.append(np.column_stack((1 - t, t)))
    points = np.einsum("ia,jb,kc,abcd->ijkd", *weights, corners, optimize=True).reshape(-1, 3)
    ids = np.arange(len(points), dtype=np.int64).reshape(tuple(n + 1 for n in counts))
    return points, ids, counts


def _cell_metrics(points: np.ndarray, block: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    p0, p1, p2, p3 = (points[column] for column in block.T)
    u, v, w = p1 - p0, p2 - p0, p3 - p0
    det = np.linalg.det(np.stack((u, v, w), axis=1))
    edges2 = sum(np.einsum("ij,ij->i", e, e) for e in (u, v, w, p2 - p1, p3 - p1, p3 - p2))
    return det, edges2


def _tetrahedra(points: np.ndarray, ids: np.ndarray) -> tuple[np.ndarray, dict]:
    base = ids[:-1, :-1, :-1].ravel()
    steps = np.array(ids.strides) // ids.itemsize
    cells = np.empty((6, len(base), 4), dtype=np.int64)
    volume = 0.0
    minimum_quality = math.inf
    orientation = 0.0
    parity = (1, -1, -1, 1, 1, -1)
    for i, (a, b, c) in enumerate(permutations(steps)):
        block = cells[i]
        np.add(base[:, None], [0, a, a + b, a + b + c], out=block)
        det, edges2 = _cell_metrics(points, block)
        if i == 0:
            orientation = np.sign(det[0])
        sign = parity[i] * orientation
        if not np.all(det * sign > 0):
            msg = "Mapped grid produced a degenerate or inverted tetrahedron"
            raise _meshers.MeshingError(msg)
        if sign < 0:
            block[:, [1, 2]] = block[:, [2, 1]]
        volumes = abs(det) / 6
        volume += float(volumes.sum())
        quality = 72 * np.sqrt(3) * volumes / edges2**1.5
        minimum_quality = min(minimum_quality, float(quality.min()))
    return cells.reshape(-1, 4), {"volume": volume, "minimum_mmg_quality": minimum_quality}


def _surface(
    ids: np.ndarray,
    points: np.ndarray,
    normals: np.ndarray,
    pairs: list[tuple[int, int]],
) -> tuple[np.ndarray, np.ndarray]:
    masks = np.zeros(ids.shape, dtype=np.uint32)
    faces = []
    for axis, pair in enumerate(pairs):
        for side, tag in zip((0, -1), pair, strict=True):
            grid = ids.take(side, axis=axis)
            masks.ravel()[grid] |= 1 << tag
            lo, hi = grid[:-1, :-1].ravel(), grid[1:, 1:].ravel()
            for middle in (grid[1:, :-1], grid[:-1, 1:]):
                tri = np.column_stack((lo, middle.ravel(), hi))
                a, b, c = points[tri[0]]
                if np.cross(b - a, c - a) @ normals[tag] < 0:
                    tri[:, [1, 2]] = tri[:, [2, 1]]
                faces.append(tri)
    return np.concatenate(faces), masks.ravel()


def mapped_grid(
    xyz: np.ndarray,
    origins: np.ndarray,
    normals: np.ndarray,
    size: float,
    budget: int,
) -> Mesh:
    """Generate an oriented Tet4 mesh with CAD face membership at boundary nodes.

    Returns:
        Mesh with signed volume and minimum MMG quality on its final coordinates.
    """
    corners, pairs = _corners(xyz, origins, normals)
    points, ids, counts = _grid(corners, size, budget)
    tets, diagnostics = _tetrahedra(points, ids)
    diagnostics["grid_cells"] = counts
    surface, masks = _surface(ids, points, normals, pairs)
    return Mesh(
        points,
        tets,
        surface,
        np.zeros(len(surface), dtype=np.uint32),
        tuple(np.empty((0, 2), dtype=np.int64) for _ in range(3)),
        diagnostics,
        constraint_masks=masks,
        constraint_names=tuple(f"face{i + 1}" for i in range(6)),
    )
