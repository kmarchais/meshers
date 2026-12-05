# Copyright (c) 2026 Kevin Marchais
"""Sample the notch bending solution at the same physical points on every mesh."""

from __future__ import annotations

from typing import TYPE_CHECKING

import cad_notch_bending_stress as bending
import numpy as np
from scipy.stats import qmc
from skfem import ElementHex2, MeshHex

from demos.solver.solver_checks import require

if TYPE_CHECKING:
    from pathlib import Path

MIN_PROBE_RADIUS = 1.51
HALF_INTERVAL = 0.5
INVERSE_ATOL = 5e-11
CELL_ATOL = 1e-8
QUAD_CORNERS = 4
BAND = 0.4  # mm
REGIONS = ("whole solid", "notch rim", "straight cap edge", "vertical notch rail")


def probes(power: int = 12) -> tuple[np.ndarray, np.ndarray]:
    """Sample fixed material regions with a common Sobol sequence.

    Returns:
        Physical probe coordinates and their material-region indices.
    """
    s, t, v = qmc.Sobol(3, scramble=True, seed=77031).random_base2(power).T
    whole = np.column_stack((12 * s, 8 * t, 4 * v))
    z = np.where(v < HALF_INTERVAL, 2 * v * BAND, 4 - 2 * (v - 0.5) * BAND)
    theta = np.pi * s
    radius = np.sqrt(1.5**2 + t * ((1.5 + BAND) ** 2 - 1.5**2))
    rim = np.column_stack((4 + radius * np.cos(theta), radius * np.sin(theta), z))
    straight = np.column_stack((1 + 10 * s, 8 - t * BAND, z))
    # Material-side quarter disks at the two vertical ends of the semicylinder.
    side = np.where(s < HALF_INTERVAL, -1.0, 1.0)
    angle = np.pi * (s % 0.5)
    d = BAND * np.sqrt(t)
    rail = np.column_stack((4 + side * (1.5 + d * np.cos(angle)), d * np.sin(angle), 4 * v))
    groups = [
        p[np.hypot(p[:, 0] - 4, p[:, 1]) >= MIN_PROBE_RADIUS] for p in (whole, rim, straight, rail)
    ]
    return np.vstack(groups), np.repeat(np.arange(len(groups)), [len(x) for x in groups])


def relative_rms(value: np.ndarray, exact: np.ndarray) -> float:
    """Compare sampled values with their reference field.

    Returns:
        RMS error divided by the RMS reference magnitude.
    """
    return float(np.linalg.norm(value - exact) / np.linalg.norm(exact))


def stress(gradient: np.ndarray) -> np.ndarray:
    """Apply the isotropic elastic law with E = 1000 MPa and zero Poisson ratio.

    Returns:
        Cauchy stress tensors in MPa.
    """
    # Small strain with E=1000 MPa and nu=0.
    return 500 * (gradient + gradient.swapaxes(-1, -2))


def _reference_coordinates(xyz: np.ndarray) -> np.ndarray:
    dx, y, z = (xyz - [4, 0, 0]).T
    right = np.divide(np.where(dx > 0, 8, -4), dx, out=np.full_like(dx, np.inf), where=dx != 0)
    top = np.divide(8, y, out=np.full_like(y, np.inf), where=y != 0)
    scale = np.minimum(right, top)
    ox, oy = 4 + scale * dx, scale * y
    along = np.where(scale < right, 1 + (12 - ox) / 12, np.where(dx > 0, oy / 8, 2 + (8 - oy) / 8))
    radial = np.hypot(dx, y)
    depth = ((radial - 1.5) / (scale * radial - 1.5)) ** (2 / 3)
    return np.column_stack((along, depth, z))


def _hex_basis(local: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    basis = [ElementHex2().lbasis(local.T, i) for i in range(27)]
    return np.stack([q for q, _ in basis], axis=1), np.stack([d.T for _, d in basis], axis=1)


def _hex_samples(  # ruff: ignore[too-many-locals] - The inverse map tracks the local Newton iterate and its logical cell.
    mesh: MeshHex,
    solution: np.ndarray,
    n: int,
    xyz: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    # Invert the curved Q2 geometry. Use the analytic ray map to guess the owner,
    # then update the logical cell if the actual quadratic boundary differs.

    z_layers = (n + 1) // 2
    param = MeshHex.init_tensor(
        np.linspace(0, 3, 3 * n + 1),
        np.linspace(0, 1, n + 1),
        np.linspace(0, 4, z_layers + 1),
    )
    scales = np.array([n, n, z_layers / 4])
    index = np.empty((3 * n, n, z_layers), dtype=np.intp)
    centers = param.p[:, param.t].mean(axis=1).T
    index[tuple((centers * scales).astype(int).T)] = np.arange(len(centers))
    logical = _reference_coordinates(xyz) * scales
    cell = np.clip(logical.astype(int), 0, np.array(index.shape) - 1)
    for _ in range(4):
        ids = index[tuple(cell.T)]
        nodes = mesh.dofs.element_dofs[:, ids].T
        coords = mesh.p.T[nodes]
        local = np.full((len(ids), 3), 0.5)
        for _ in range(10):
            shape, deriv = _hex_basis(local)
            residual = np.einsum("ni,nij->nj", shape, coords) - xyz
            jac = np.einsum("nia,nib->nab", coords, deriv)
            if np.abs(residual).max() < INVERSE_ATOL:
                break
            local -= np.linalg.solve(jac, residual[..., None])[..., 0]
        else:
            message = "Curved hex inverse did not reproduce physical probes"
            raise ValueError(message)
        wrong = np.any((local < -CELL_ATOL) | (local > 1 + CELL_ATOL), axis=1)
        if not wrong.any():
            u = solution[nodes]
            grad = np.einsum("nia,nib->nab", u, deriv) @ np.linalg.inv(jac)
            return np.einsum("ni,nij->nj", shape, u), stress(grad)
        # Interpolate the original logical coordinates with the same corner ordering.
        origin = param.p.T[param.t[0, ids[wrong]]]
        local_origin = ElementHex2.doflocs[0]
        logical_basis = param.p.T[param.t[1:4, ids[wrong]].T] - origin[:, None, :]
        axis_map = np.linalg.solve(ElementHex2.doflocs[1:4] - local_origin, logical_basis)
        logical = (origin + np.einsum("ni,nij->nj", local[wrong] - local_origin, axis_map)) * scales
        cell[wrong] = np.clip(np.floor(logical).astype(int), 0, np.array(index.shape) - 1)
    message = f"No verified reference cell for {xyz[wrong][:3]} {local[wrong][:3]} at n={n}"
    raise ValueError(message)


def _wall_moment(mesh: MeshHex, solution: np.ndarray) -> float:
    # Integrate directly on the known Q2 wall faces in parametric coordinates.
    on_wall = np.isclose(np.linalg.norm(mesh.p[:2].T - [4, 0], axis=1), 1.5)
    corner_mask = on_wall[mesh.t.T]
    at_wall = corner_mask.sum(axis=1) == QUAD_CORNERS
    wall = mesh.dofs.element_dofs[:, at_wall].T
    require(
        np.all(corner_mask[at_wall] == corner_mask[at_wall][0]),
        "Inconsistent local wall face on reference hexes",
    )
    face = ElementHex2.doflocs[:8][corner_mask[at_wall][0]]
    (fixed,) = np.flatnonzero(np.ptp(face, axis=0) == 0)
    axes = np.flatnonzero(np.arange(3) != fixed)
    knots, weights = np.polynomial.legendre.leggauss(4)
    local = np.full((16, 3), face[0, fixed])
    local[:, axes] = (np.array(np.meshgrid(knots, knots)).reshape(2, -1).T + 1) / 2
    shape, deriv = _hex_basis(local)
    coords = mesh.p.T[wall]
    tangent = np.einsum("qna,eni->eqai", deriv[:, :, axes], coords)
    area = (
        np.linalg.norm(np.cross(tangent[:, :, 0], tangent[:, :, 1]), axis=-1)
        * np.outer(weights, weights).ravel()
        / 4
    )
    return bending.bending_stress(shape @ coords, shape @ solution[wall], area)


def reference_level(n: int, path: Path) -> dict:
    """Solve a curved hex reference and save the fields at the common probes.

    Returns:
        Reference level, degrees of freedom, energy and wall bending stress.
    """
    xyz, _ = probes()

    basis, u, energy = bending.reference_solution(
        n,
        curved=True,
        solve_free=lambda k, b: bending._solve_tet4(k, b)[0],  # ruff: ignore[private-member-access] - Use the reference CG solver and residual check.
    )
    mesh = basis.mesh
    solution = u[np.asarray(basis.split_indices())].T
    hoop = _wall_moment(mesh, solution)
    results = [_hex_samples(mesh, solution, n, x) for x in np.array_split(xyz, 12)]
    displacements, sigma = (np.concatenate(items) for items in zip(*results, strict=True))
    np.savez(path, u=displacements, sigma=sigma)
    return {"n": n, "dofs": int(basis.N), "energy_Nmm": energy, "hoop_MPa": hoop}
