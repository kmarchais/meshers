# Copyright (c) 2026 Kevin Marchais

"""Geometry metrics for trilinear Hex8 cells in VTK order."""

import math
from itertools import product

import numpy as np

from . import _meshers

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
