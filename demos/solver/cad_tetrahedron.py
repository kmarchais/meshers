# Copyright (c) 2026 Kevin Marchais

"""Manufactured Tet4 elasticity on the 6 mm CAD simplex, in dimensionless coordinates."""

from __future__ import annotations

import itertools
from time import perf_counter
from typing import TYPE_CHECKING

import meshers
import numpy as np
from convergence import ElementQuadrature, _solve_dirichlet, exact  # ruff: ignore[import-private-name] - identical reduced solve for every CAD mesh.
from solver_checks import require

from tools.cad_tetrahedron import worker_peak_bytes

if TYPE_CHECKING:
    from numpy.typing import NDArray

LENGTH_MM = 6.0
FACE_NAMES = ("x=0", "x+y+z=6", "z=0", "y=0")


def _duffy(order: int) -> tuple[NDArray, NDArray]:
    """Map a product Gauss-Legendre rule on the cube to the simplex.

    Returns:
        Barycentric coordinates and weights normalized to a tetrahedron mean.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    a, b, c = np.array(list(itertools.product((nodes + 1) / 2, repeat=3))).T
    xyz = np.column_stack((a, (1 - a) * b, (1 - a) * (1 - b) * c))
    product = np.prod(list(itertools.product(weights / 2, repeat=3)), axis=1)
    return np.column_stack((1 - xyz.sum(axis=1), xyz)), 6 * (1 - a) ** 2 * (1 - b) * product


def _energy_density(gradient: NDArray) -> NDArray:
    strain = (gradient + np.swapaxes(gradient, -1, -2)) / 2
    return np.trace(strain, axis1=-2, axis2=-1) ** 2 + 2 * np.sum(strain**2, axis=(-2, -1))


def _reference_norms() -> NDArray:
    # On the unit simplex, integral(sin²X sin²Y sin²Z) = 1/48 - 35/(256π²),
    # and integral(cos²X sin²Y sin²Z) = 1/48 - 5/(256π²), with X,Y,Z = πx,πy,πz.
    # The strain-energy norm counts (du/dx)² three times and the other derivatives once.
    return np.sqrt([1 / 48 - 35 / (256 * np.pi**2), 5 * np.pi**2 / 48 - 25 / 256])


def _independent_errors(quadrature: ElementQuadrature, displacement: NDArray) -> NDArray:
    mesh = quadrature.mesh
    coords = mesh.points[mesh.tetrahedra]
    local = displacement[mesh.tetrahedra]
    gradient = np.einsum("tia,tib->tab", local, quadrature.gradients)
    total = np.zeros(4)
    for bary, weight in zip(*_duffy(4), strict=True):
        u, grad, _ = exact(np.einsum("i,tij->tj", bary, coords))
        delta = np.einsum("i,tij->tj", bary, local) - u
        total += weight * np.array([
            quadrature.volumes @ np.sum(delta**2, axis=1),
            quadrature.volumes @ _energy_density(gradient - grad),
            quadrature.volumes @ np.sum(u**2, axis=1),
            quadrature.volumes @ _energy_density(grad),
        ])
    return np.sqrt(total)


def solve(  # ruff: ignore[too-many-locals, too-many-arguments] - keep timed stages on the same arrays.
    points: NDArray,
    tets: NDArray,
    surface: NDArray,
    tags: NDArray,
    distance_mm: float,
    *,
    frustum: bool = False,
) -> dict:
    """Apply the manufactured displacement on all labelled faces.

    Returns:
        Free DOFs, algebraic residual, relative field errors and costs by stage.
    """
    start = perf_counter()
    if frustum:
        face_tags = np.arange(1, 7)
        require(np.array_equal(np.unique(tags), face_tags), "Expected six original CAD face tags")
        counts = {str(tag): len(np.unique(surface[tags == tag])) for tag in face_tags}
        # The independent tagged OCC audit checks these same facets against the exchange file.
        mesh = meshers.Mesh((points - [10, -18, 120]) / LENGTH_MM, tets, surface, tags, (), {})
    else:
        require(
            np.array_equal(np.unique(tags), [1, 2, 3, 4]),
            "Expected four original CAD face tags",
        )
        patches = [surface[tags == tag] for tag in range(1, 5)]
        # Check physical planes because the tilted face carries nonzero displacement.
        x, tilted, z, y = (points[np.unique(patch)] for patch in patches)
        residuals = (x[:, 0], (tilted.sum(axis=1) - LENGTH_MM) / np.sqrt(3), z[:, 2], y[:, 1])
        require(all(abs(r).max() <= distance_mm for r in residuals), "Unexpected CAD face label")
        mesh = meshers.Mesh(points / LENGTH_MM, tets, np.vstack(patches), np.sort(tags), (), {})
        counts = dict(zip(FACE_NAMES, map(len, (x, tilted, z, y)), strict=True))
    quadrature = ElementQuadrature.from_mesh(mesh, affine=False)
    matrix, rhs = quadrature.assemble()
    assembled = perf_counter()
    displacement, free, iterations, residual = _solve_dirichlet(mesh, matrix, rhs, affine=False)
    solved = perf_counter()
    solve_peak = worker_peak_bytes()
    integrals = _independent_errors(quadrature, displacement)
    reference = integrals[2:] if frustum else _reference_norms()
    original = quadrature.errors(displacement)
    relative = integrals[:2] / reference
    return {
        "relative_l2": relative[0],
        "relative_energy": relative[1],
        "relative_l2_four_point": original["l2_displacement_error"] / reference[0],
        "relative_energy_four_point": original["energy_error"] / reference[1],
        "reference_l2_dimensionless": reference[0],
        "reference_energy_dimensionless": reference[1],
        "free_dofs": free,
        "dirichlet_nodes_per_face": counts,
        "cg_iterations": iterations,
        "relative_residual": residual,
        "max_edge_mm": quadrature.max_edge * LENGTH_MM,
        "assembly_seconds": assembled - start,
        "solve_seconds": solved - assembled,
        "error_integration_seconds": perf_counter() - solved,
        "peak_through_solve_bytes": solve_peak,
    }
