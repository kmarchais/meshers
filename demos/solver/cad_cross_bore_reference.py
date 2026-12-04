# Copyright (c) 2026 Kevin Marchais

"""Replay the scikit-fem elasticity check on the two archived crossed-bore meshes."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from cad_generalization import _run_mesh  # ruff: ignore[import-private-name] - reproduce the archived mesh.
from pueue_progress import Job
from scipy.sparse.linalg import LinearOperator, cg
from skfem import Basis, ElementTetP2, ElementVector, LinearForm, MeshTet, asm
from skfem.models.elasticity import linear_elasticity

ARCHIVE = Path("benchmarks/cad/features/2026-12-04-crossed-bore-speed.json")


@LinearForm
def _body_force(test: np.ndarray, quadrature: dict) -> np.ndarray:
    return -18e-4 * quadrature["x"][0] * test[0]


def _energy_error(basis: Basis, displacement: np.ndarray) -> float:
    gradient = basis.interpolate(displacement).grad
    strain_error = (gradient + gradient.swapaxes(0, 1)) / 2
    exact_xx = 3e-4 * basis.global_coordinates()[0] ** 2
    strain_error[0, 0] -= exact_xx
    # Lambda = mu = 1. Only the xx strain of the exact displacement is nonzero.
    density = 2 * (strain_error**2).sum((0, 1)) + np.trace(strain_error, axis1=0, axis2=1) ** 2
    relative_error = np.sqrt((density * basis.dx).sum() / (3 * exact_xx**2 * basis.dx).sum())
    return float(relative_error)


def _solve(case: dict) -> tuple[int, float]:
    path = Path(case["input"])
    np.testing.assert_equal(sha256(path.read_bytes()).hexdigest(), case["sha256"])
    mesh, _ = _run_mesh(path, case, case["size_mm"])
    points = mesh.points - case["center_mm"]
    basis = Basis(MeshTet(points.T, mesh.tetrahedra.T), ElementVector(ElementTetP2()), intorder=4)
    stiffness = asm(linear_elasticity(1.0, 1.0), basis)
    load = asm(_body_force, basis)
    boundary = basis.get_dofs().all()
    free = basis.complement_dofs(boundary)
    displacement = np.zeros(basis.N)
    fixed_x = np.intersect1d(basis.split_indices()[0], boundary)
    displacement[fixed_x] = 1e-4 * basis.doflocs[0, fixed_x] ** 3
    matrix = stiffness[free][:, free]
    inverse_diagonal = 1.0 / matrix.diagonal()
    displacement[free], info = cg(
        matrix,
        (load - stiffness @ displacement)[free],
        rtol=1e-12,
        atol=0,
        maxiter=3000,
        M=LinearOperator(matrix.shape, matvec=lambda v: inverse_diagonal * v),
    )
    np.testing.assert_equal(info, 0)
    return len(free), _energy_error(basis, displacement)


def main() -> None:
    """Compare independent P2 solutions to the benchmark workers on the same inputs."""
    archive = json.loads(ARCHIVE.read_bytes())
    study = archive["studies"]["confirmation"]
    routes = ["adapt-seed", "gmsh-hxt"]
    with Job(parts=routes) as job:
        for route in routes:
            with job.part(route) as part:
                part.update(0, "Assemble and solve", force=True)
                index = next(i for i, case in enumerate(study["cases"]) if case["route"] == route)
                expected = study["runs"][index]["fea"]
                free, error = _solve(study["cases"][index])
                np.testing.assert_equal(free, expected["free_dofs"])
                np.testing.assert_allclose(
                    error,
                    expected["relative_energy_error"],
                    atol=1e-12,
                    rtol=0,
                )
                part.update(1, "Energy and free DOFs reproduced", free_dofs=free, force=True)
                job.result(route, free_dofs=free, relative_energy_error=error)


if __name__ == "__main__":
    main()
