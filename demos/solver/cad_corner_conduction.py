# Copyright (c) 2026 Kevin Marchais

"""Steady conduction in the extruded square sectors of the CAD feature benchmark."""

from __future__ import annotations

from dataclasses import replace
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np
from scipy.integrate import quad
from scipy.sparse import coo_array
from scipy.sparse.linalg import spsolve

if TYPE_CHECKING:
    from meshers import Mesh

HALF_WIDTH = 4.0
HEIGHT = 1.0
WALL_TOL_MM = 1e-8
RESIDUAL_LIMIT = 1e-8


def grade_corner(mesh: Mesh, power: float) -> Mesh:
    """Grade the square sector toward the apex while fixing its outer walls and extrusion height.

    Returns:
        The original connectivity and face labels on the transformed nodes.
    """
    points = mesh.points.copy()
    radial = np.abs(points[:, :2]).max(axis=1) / HALF_WIDTH
    points[:, :2] *= radial[:, None] ** (power - 1)
    return replace(mesh, points=points, diagnostics={"corner_grade": power})


def _polar(xy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x, y = xy[..., 0], xy[..., 1]
    theta = np.arctan2(y, x) % (2 * np.pi)
    # CAD exchange roundoff on the positive-x flank can wrap 0 to 2 pi.
    return np.hypot(x, y), np.where(theta > 2 * np.pi - 1e-10, 0, theta)


def _outer(mesh: Mesh) -> np.ndarray:
    triangles = mesh.points[mesh.surface]
    on_box = np.zeros(len(triangles), dtype=bool)
    for axis in (0, 1):
        for wall in (-HALF_WIDTH, HALF_WIDTH):
            on_box |= np.all(abs(triangles[:, :, axis] - wall) < WALL_TOL_MM, axis=1)
    # Each Dirichlet patch must be a complete tagged outer face.
    tags = np.unique(mesh.boundary_tags[on_box])
    np.testing.assert_array_equal(on_box, np.isin(mesh.boundary_tags, tags))
    return on_box


def _boundary_work(xyz: np.ndarray, temperature: np.ndarray, alpha: float) -> tuple[float, float]:
    # Integrate only the outer walls. The two radial flanks and the caps are insulated.
    uv, w = np.polynomial.legendre.leggauss(8)
    uv = (uv + 1) / 2
    u, v = np.meshgrid(uv, uv)
    bary = np.column_stack(((1 - u).ravel() * (1 - v).ravel(), u.ravel(), ((1 - u) * v).ravel()))
    weight = (np.outer(w, w) * (1 - u) / 4).ravel()
    work = exact = 0.0
    for start in range(0, len(xyz), 512):
        tri = xyz[start : start + 512]
        normal = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        radius, theta = _polar(bary @ tri)
        flux = (
            alpha
            * radius ** (alpha - 1)
            * (
                np.cos((alpha - 1) * theta) * normal[:, 0, None]
                - np.sin((alpha - 1) * theta) * normal[:, 1, None]
            )
        )
        work += ((temperature[start : start + 512] @ bary.T) * flux @ weight).sum()
        exact += ((radius**alpha * np.cos(alpha * theta)) * flux @ weight).sum()
    return float(work), float(exact)


def solve_corner(mesh: Mesh, angle_deg: float) -> dict:  # ruff: ignore[too-many-locals] - assembly and independent energy checks.
    """Solve unit-conductivity Tet4 diffusion and evaluate the global energy-norm error.

    Returns:
        Relative error, energy integrals, solver residual and cost in seconds.

    Raises:
        ValueError: Invalid cell orientation, energy integral or residual.
    """
    angle = np.deg2rad(angle_deg)
    alpha = np.pi / angle
    start = perf_counter()
    cells = mesh.tetrahedra
    xyz = mesh.points[cells]
    jac = xyz[:, 1:] - xyz[:, :1]
    det = np.linalg.det(jac)
    if np.min(det) <= 0:
        msg = "Corner conduction requires positive Tet4 cells"
        raise ValueError(msg)
    grad = np.linalg.inv(jac).transpose(0, 2, 1)
    grad = np.concatenate((-grad.sum(axis=1, keepdims=True), grad), axis=1)
    local = (grad @ grad.transpose(0, 2, 1)) * (det / 6)[:, None, None]
    i, j = np.broadcast_arrays(cells[:, :, None], cells[:, None, :])
    n = len(mesh.points)
    matrix = coo_array((local.ravel(), (i.ravel(), j.ravel())), shape=(n, n)).tocsr()
    outer = _outer(mesh)
    fixed = np.unique(mesh.surface[outer])
    free = np.setdiff1d(np.arange(n), fixed)
    field = np.zeros(n)
    radius, theta = _polar(mesh.points[fixed])
    field[fixed] = radius**alpha * np.cos(alpha * theta)
    reduced = matrix[free][:, free]
    rhs = -(matrix @ field)[free]
    assembled = perf_counter()
    field[free] = spsolve(reduced, rhs)
    solved = perf_counter()
    residual = float(np.linalg.norm(reduced @ field[free] - rhs) / np.linalg.norm(rhs))
    # Radial integration of |grad T|² leaves a smooth angular integral on each square side.
    breaks = np.arange(np.pi / 4, angle, np.pi / 2)
    integral, _ = quad(
        lambda t: (HALF_WIDTH / max(abs(np.cos(t)), abs(np.sin(t)))) ** (2 * alpha),
        0,
        angle,
        points=breaks,
        epsabs=1e-12,
    )
    exact = HEIGHT * alpha / 2 * integral
    fe_energy = float(field @ (matrix @ field))
    work, outer_energy = _boundary_work(
        mesh.points[mesh.surface[outer]],
        field[mesh.surface[outer]],
        alpha,
    )
    np.testing.assert_allclose(outer_energy, exact, rtol=1e-8, atol=0)
    error_sq = (exact + fe_energy - 2 * work) / exact
    if not (error_sq >= 0 and residual < RESIDUAL_LIMIT):
        msg = "Corner energy identity or equilibrium residual failed"
        raise ValueError(msg)
    return {
        "relative_energy_error": float(np.sqrt(error_sq)),
        "exact_energy": exact,
        "boundary_reference_energy": outer_energy,
        "discrete_energy": fe_energy,
        "exact_flux_work": work,
        "corner_exponent": alpha,
        "free_dofs": len(free),
        "relative_residual": residual,
        "assembly_s": assembled - start,
        "solve_s": solved - assembled,
        "dirichlet_face_tags": np.unique(mesh.boundary_tags[outer]).tolist(),
    }
