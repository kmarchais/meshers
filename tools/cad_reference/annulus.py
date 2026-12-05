# Copyright (c) 2026 Kevin Marchais

"""Build the prescribed annular Hex8 grids used in the pressure study."""

import math

import numpy as np
from meshers import HexMesh
from meshers._hex import HEX_CORNERS, hex_metrics  # ruff: ignore[import-private-name] - certify cells with the existing Hex8 metric.

_MIN_RING_CELLS = 3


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
        constraint_face_tags=tuple(range(1, 5)),
    )
