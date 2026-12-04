# Copyright (c) 2026 Kevin Marchais

"""Generate mapped Hex8 cells or split their grid into conforming Tet4 cells."""

import math
from itertools import combinations, permutations, product

import numpy as np

from . import _meshers
from ._cad_import import LINEAR_MM, straight_size_ratio
from .mesh import HexMesh, Mesh

_MIN_RING_CELLS = 3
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
    cells_per_block: int = 6,
) -> tuple[np.ndarray, np.ndarray, list[int]]:
    # Size each axis by the mean length of its four CAD edges.
    counts = []
    for axis in range(3):
        ratio = float(np.linalg.norm(np.diff(corners, axis=axis), axis=-1).mean()) / size
        if not ratio <= budget:
            msg = "Mapped grid exceeds the cell budget"
            raise ValueError(msg)
        counts.append(max(1, math.ceil(ratio)))
    if cells_per_block * math.prod(counts) > budget:
        msg = "Mapped grid exceeds the cell budget"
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


# VTK_HEXAHEDRON ordering on the reference unit cube.
HEX_CORNERS = np.array([
    (0, 0, 0),
    (1, 0, 0),
    (1, 1, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (1, 1, 1),
    (0, 1, 1),
])


def hex_metrics(points: np.ndarray, cells: np.ndarray) -> tuple[np.ndarray, float]:
    """Certify the triquadratic determinant and integrate signed cell volumes.

    Returns:
        Integrated volumes and the lowest Bernstein coefficient over all cells.

    Raises:
        MeshingError: A cell lacks a strictly positive determinant certificate.
    """
    volumes = np.empty(len(cells))
    minimum = math.inf
    for start in range(0, len(cells), 2048):
        coords = points[cells[start : start + 2048]]
        coords -= coords[:, :1].copy()
        coeff = np.empty((len(coords), 3, 3, 3))
        for index in product(range(3), repeat=3):
            t = np.array(index) / 2
            weights = np.where(HEX_CORNERS, t, 1 - t)
            deriv = (
                (2 * HEX_CORNERS - 1) * np.roll(weights, 1, axis=1) * np.roll(weights, 2, axis=1)
            )
            coeff[slice(None), *index] = np.linalg.det(coords.transpose(0, 2, 1) @ deriv)
        # Convert tensor-product midpoint samples to degree-two Bernstein coefficients.
        for axis in (1, 2, 3):
            line = coeff.swapaxes(0, axis)
            line[1] = 2 * line[1] - (line[0] + line[2]) / 2
        if not np.all(coeff > 0):
            msg = "Could not certify a positive Hex8 Jacobian"
            raise _meshers.MeshingError(msg)
        minimum = min(minimum, float(np.min(coeff)))
        volumes[start : start + len(coords)] = coeff.mean(axis=(1, 2, 3))
    return volumes, minimum


def _hex_mesh(
    points: np.ndarray,
    ids: np.ndarray,
    counts: list[int],
    pairs: list[tuple[int, int]],
    normals: np.ndarray,
) -> HexMesh:
    a, b, c = np.array(ids.strides) // ids.itemsize
    base = ids[:-1, :-1, :-1].ravel()
    cells = base[:, None] + HEX_CORNERS @ [a, b, c]
    p = points[cells[0]]
    if np.linalg.det(p[[1, 3, 4]] - p[0]) < 0:
        cells = cells[:, [0, 3, 2, 1, 4, 7, 6, 5]]
    volumes, minimum = hex_metrics(points, cells)
    masks = np.zeros(len(points), dtype=np.uint32)
    faces = []
    tags = []
    for axis, pair in enumerate(pairs):
        for side, tag in zip((0, -1), pair, strict=True):
            grid = ids.take(side, axis=axis)
            masks[grid] |= 1 << tag
            quad = np.column_stack([
                x.ravel() for x in (grid[:-1, :-1], grid[1:, :-1], grid[1:, 1:], grid[:-1, 1:])
            ])
            p = points[quad[0]]
            if np.cross(p[1] - p[0], p[3] - p[0]) @ normals[tag] < 0:
                quad = quad[:, [0, 3, 2, 1]]
            faces.append(quad)
            tags.append(np.full(len(quad), tag + 1, dtype=np.uint32))
    return HexMesh(
        points,
        cells,
        np.concatenate(faces),
        np.concatenate(tags),
        (),
        {"volume": float(volumes.sum()), "minimum_jacobian_bound": minimum, "grid_cells": counts},
        masks,
        tuple(f"face{i + 1}" for i in range(6)),
    )


def mapped_grid(  # ruff: ignore[too-many-arguments] - shared CAD controls.
    xyz: np.ndarray,
    origins: np.ndarray,
    normals: np.ndarray,
    size: float,
    budget: int,
    *,
    hex8: bool = False,
) -> Mesh | HexMesh:
    """Generate an oriented volume mesh with CAD face membership at boundary nodes.

    Returns:
        Mesh with signed volume and minimum MMG quality on its final coordinates.
    """
    corners, pairs = _corners(xyz, origins, normals)
    points, ids, counts = _grid(corners, size, budget, 1 if hex8 else 6)
    if hex8:
        return _hex_mesh(points, ids, counts, pairs, normals)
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


def annular_hex(annulus: tuple, size: float, sectors: int, budget: int) -> HexMesh:
    """Sweep concentric rings between the imported caps.

    Returns:
        A certified Hex8 grid with shared seam nodes and outward boundary quads.

    Raises:
        ValueError: The requested grid exceeds the cell budget.
    """
    sweep, (inner, outer) = annulus[3:5]
    axial_ratio = straight_size_ratio(math.hypot(*sweep), size)
    ratios = (math.tau * outer / size, (outer - inner) / size, axial_ratio)
    if max(ratios) > budget:
        msg = "Annular grid exceeds the cell budget"
        raise ValueError(msg)
    angular, radial, axial = (max(1, math.ceil(value)) for value in ratios)
    angular = max(angular, sectors, _MIN_RING_CELLS)
    return annular_hex_counts(annulus, radial, angular, axial, budget)


def annular_hex_counts(  # ruff: ignore[too-many-locals] - grid topology and face labels.
    annulus: tuple,
    radial: int,
    angular: int,
    axial: int,
    budget: int,
) -> HexMesh:
    """Build the annular grid for the specified cell counts.

    Returns:
        Certified Hex8 cells and labeled exterior quads.

    Raises:
        ValueError: Counts are too small or exceed the cell budget.
    """
    center, u, v, sweep, (inner, outer), seams, walls, caps, rails = annulus
    if min(radial, axial) < 1 or angular < _MIN_RING_CELLS or radial * angular * axial > budget:
        msg = "Invalid annular grid counts or cell budget exceeded"
        raise ValueError(msg)

    step = math.tau / angular
    fraction = np.linspace(0, 1, radial + 1)[:, None]
    angle = (
        seams[0] + np.arange(angular) * step + fraction * math.remainder(seams[1] - seams[0], step)
    )
    radius = inner + fraction * (outer - inner)
    base = (
        center + (radius * np.cos(angle))[..., None] * u + (radius * np.sin(angle))[..., None] * v
    )
    points = (base[:, :, None] + np.linspace(0, 1, axial + 1)[:, None] * sweep).reshape(-1, 3)
    ids = np.arange(len(points)).reshape(radial + 1, angular, axial + 1)
    # The opposite cap can have a different trim endpoint after CAD exchange.
    # Preserve both ends of each verified straight rail before certifying cells.
    outer_column = round((seams[1] - angle[-1, 0]) / step) % angular
    for column, ends in zip((ids[0, 0], ids[-1, outer_column]), rails, strict=True):
        points[column] = np.linspace(ends[0], ends[1], axial + 1)
    wrapped = np.concatenate((ids, ids[:, :1]), axis=1)
    blocks = np.stack(
        [wrapped[r : r + radial, a : a + angular, z : z + axial] for r, a, z in HEX_CORNERS],
        axis=-1,
    )
    cells = blocks.reshape(-1, 8)
    volumes, minimum = hex_metrics(points, cells)
    masks = np.zeros(len(points), dtype=np.uint32)
    faces, tags = [], []
    for slab, corners, tag in (
        (blocks[0], [0, 4, 7, 3], walls[0]),
        (blocks[-1], [1, 2, 6, 5], walls[1]),
        (blocks[:, :, 0], [0, 3, 2, 1], caps[0]),
        (blocks[:, :, -1], [4, 5, 6, 7], caps[1]),
    ):
        quad = slab.reshape(-1, 8)[:, corners]
        faces.append(quad)
        tags.append(np.full(len(quad), tag, dtype=np.uint32))
        masks[quad] |= 1 << (tag - 1)
    return HexMesh(
        points,
        cells,
        np.concatenate(faces),
        np.concatenate(tags),
        (),
        {
            "volume": float(volumes.sum()),
            "minimum_jacobian_bound": minimum,
            "grid_cells": [radial, angular, axial],
        },
        masks,
        tuple(f"face{i + 1}" for i in range(4)),
    )
