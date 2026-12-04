# Copyright (c) 2026 Kevin Marchais

"""Regression checks for solver metadata and the four crossing curves."""

import json
import sys
from dataclasses import replace
from functools import partial
from hashlib import sha256
from pathlib import Path
from unittest.mock import Mock

import meshers
import numpy as np
import pytest
from meshers import Mesh

ROOT = Path(__file__).resolve().parents[2]


def test_crossing_curves_must_all_join_the_two_tips(monkeypatch):
    pytest.importorskip("OCP")
    monkeypatch.syspath_prepend(str(ROOT / "demos" / "solver"))
    from cad_feature_remesh import _four_arcs  # ruff: ignore[import-outside-top-level] - import after installing the demo path.

    four_arcs = np.array([[a, b] for via in range(2, 6) for a, b in [(0, via), (via, 1)]])
    assert _four_arcs(four_arcs)[1]
    loop = np.array([[6, 7], [7, 8], [8, 6]])
    assert not _four_arcs(np.vstack((four_arcs, loop)))[1]


def test_quadratic_readback_retains_parameters_and_independent_constraint_bits(monkeypatch):
    pytest.importorskip("pueue_progress")
    pytest.importorskip("OCP")
    pytest.importorskip("gmsh")
    pytest.importorskip("vtkmodules")
    monkeypatch.syspath_prepend(str(ROOT / "demos" / "solver"))
    from cad_generalization import _quadratic_space  # ruff: ignore[import-outside-top-level] - optional solver dependencies.

    seed_file = ROOT / "benchmarks/cad/features/short-bevel-gmsh-hxt-seed.npz"
    with np.load(seed_file, allow_pickle=False) as arrays:
        seed = Mesh(arrays["points"], arrays["cells"], arrays["surface"], arrays["tags"], (), {})
    nfaces = int(seed.boundary_tags.max())
    masks = np.zeros(len(seed.points), dtype=np.uint32)
    np.bitwise_or.at(
        masks,
        seed.surface.ravel(),
        np.repeat(1 << (nfaces - seed.boundary_tags), 3).astype(masks.dtype),
    )
    seed = replace(
        seed,
        parameters=seed.points.copy(),
        constraint_masks=masks,
        constraint_names=tuple(f"patch{i}" for i in range(nfaces)),
    )
    result = _quadratic_space(seed)
    expected = np.zeros(len(result.points), dtype=masks.dtype)
    np.bitwise_or.at(
        expected,
        result.surface.ravel(),
        np.repeat(1 << (nfaces - result.boundary_tags), 6).astype(masks.dtype),
    )
    np.testing.assert_array_equal(result.parameters, result.points)
    np.testing.assert_array_equal(result.constraint_masks, expected)


def _volume_energies(vertices, gradient, alpha, order):  # ruff: ignore[too-many-locals] - tensor quadrature and independent energy integrals.
    # Sort toward the singular axis, then cluster the integration points at that edge.
    rank = np.argsort(np.linalg.norm(vertices[:, :, :2], axis=2), axis=1)
    vertices = np.take_along_axis(vertices, rank[:, :, None], axis=1)
    nodes, weights = np.polynomial.legendre.leggauss(order)
    s, t, v = np.meshgrid(*[(nodes + 1) / 2] * 3, indexing="ij")
    u, b = s**3, t**3
    barycentric = np.array([1 - u, u * (1 - b), u * b * (1 - v), u * b * v]).reshape(4, -1).T
    weights = (np.einsum("i,j,k->ijk", weights, weights, weights) * 9 * s**8 * t**5 / 8).ravel()
    error = exact = 0.0
    for i in range(0, len(vertices), 24):
        cell = vertices[i : i + 24]
        jacobian = abs(np.linalg.det(cell[:, 1:] - cell[:, :1]))
        xyz = barycentric @ cell
        x, y = xyz[:, :, 0], xyz[:, :, 1]
        theta = np.arctan2(y, x) % (2 * np.pi)
        magnitude = alpha * np.hypot(x, y) ** (alpha - 1)
        angle = (alpha - 1) * theta
        derivatives = np.stack(
            (magnitude * np.cos(angle), -magnitude * np.sin(angle), np.zeros_like(x)),
            axis=2,
        )
        error += jacobian @ (
            ((derivatives - gradient[i : i + 24, None]) ** 2).sum(axis=2) @ weights
        )
        exact += jacobian @ ((derivatives**2).sum(axis=2) @ weights)
    return np.sqrt(error / exact), exact


@pytest.mark.parametrize(
    ("name", "angle", "native"),
    [
        ("reentrant-corner", 270, "orthogonal"),
        ("sharp-v-notch", 330, "lattice-prism"),
    ],
)
@pytest.mark.parametrize("use_hxt", [False, True])
def test_corner_energy_by_independent_volume_integration(monkeypatch, name, angle, native, use_hxt):  # ruff: ignore[too-many-locals] - independent scalar assembly and volume integral.
    skfem = pytest.importorskip("skfem")
    pytest.importorskip("pueue_progress")
    pytest.importorskip("OCP")
    pytest.importorskip("gmsh")
    pytest.importorskip("vtkmodules")
    monkeypatch.syspath_prepend(str(ROOT / "demos" / "solver"))
    from cad_corner_conduction import solve_corner  # ruff: ignore[import-outside-top-level] - optional benchmark dependencies.
    from cad_generalization import _run_mesh  # ruff: ignore[import-outside-top-level] - optional benchmark dependencies.
    from scipy.sparse.linalg import spsolve  # ruff: ignore[import-outside-top-level] - optional solver.
    from skfem.models.poisson import laplace  # ruff: ignore[import-outside-top-level] - optional solver.

    path = ROOT / "benchmarks" / "cad" / "features" / (name + ".step")
    mesh, _ = _run_mesh(path, {"route": "gmsh-hxt" if use_hxt else native}, 0.8)
    reference = solve_corner(mesh, angle)
    domain = skfem.MeshTet(mesh.points.T, mesh.tetrahedra.T)
    basis = skfem.Basis(domain, skfem.ElementTetP1())
    outer = domain.facets_satisfying(
        lambda p: np.isclose(abs(p[0]), 4) | np.isclose(abs(p[1]), 4),
        boundaries_only=True,
    )
    fixed = basis.get_dofs(facets=outer).all()
    free = basis.complement_dofs(fixed)
    assert len(free) == reference["free_dofs"]
    alpha = 180 / angle
    x, y = basis.doflocs[:2, fixed]
    theta = np.arctan2(y, x) % (2 * np.pi)
    theta[theta > 2 * np.pi - 1e-10] = 0
    temperature = np.zeros(basis.N)
    temperature[fixed] = np.hypot(x, y) ** alpha * np.cos(alpha * theta)
    matrix = skfem.asm(laplace, basis)
    temperature[free] = spsolve(matrix[free][:, free], -(matrix @ temperature)[free])
    gradient = basis.interpolate(temperature).grad[:, :, 0].T
    for order in (10, 18):
        error, exact = _volume_energies(domain.p.T[domain.t.T], gradient, alpha, order)
        assert error == pytest.approx(reference["relative_energy_error"], abs=1e-6)
        assert exact == pytest.approx(reference["exact_energy"], rel=1e-6)


def test_stepped_sleeve_clamp_reproduces_archived_compliance(monkeypatch, tmp_path):
    for package in ("OCP", "gmsh", "skfem", "vtkmodules", "pueue_progress"):
        pytest.importorskip(package)
    monkeypatch.syspath_prepend(str(ROOT / "demos" / "solver"))
    monkeypatch.syspath_prepend(str(ROOT / "crates" / "meshers-python" / "tests"))
    from cad_sleeve_tet4 import clamp, fixture  # ruff: ignore[import-outside-top-level] - optional solver dependencies.

    archive = ROOT / "benchmarks/cad/corpus/2026-12-01-sleeve-tet4.json"
    reference = next(
        row
        for row in json.loads(archive.read_bytes())["runs"]
        if row["route"] == "public" and row["ext"] == "step" and row["angle"] is None
    )
    path, _, to_local = fixture(tmp_path, "step", None, reference["inner"], reference["scale"])
    mesh = meshers.generate_cad(path, method="revolution", size=reference["size_mm"])
    measured = clamp(to_local(mesh.points), mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    assert measured["free_dofs"] == reference["free_dofs"]
    assert measured["relative_error"] == pytest.approx(reference["relative_error"], rel=1e-8)


def test_shell_requires_thickness_even_without_an_area_limit(monkeypatch):
    for package in ("OCP", "gmsh", "vtkmodules", "pueue_progress"):
        pytest.importorskip(package)
    monkeypatch.syspath_prepend(str(ROOT / "demos" / "solver"))
    from cad_generalization import _worker  # ruff: ignore[import-outside-top-level] - optional solver dependencies.

    archive = ROOT / "benchmarks/cad/features/2026-12-04-shell-repair.json"
    case = json.loads(archive.read_bytes())["studies"]["comparison"]["cases"][1]
    del case["face_area_limit"]
    case["thickness_tolerance_mm"] = 0.0001
    result = _worker(case, ROOT, None)
    assert result["status"] == "outside_wall_thickness_tolerance"
    assert "fea" not in result
    assert "face_areas_mm2" not in result["geometry"]


def test_ligament_worker_checks_and_records_phase_reference(monkeypatch, tmp_path):
    for package in ("OCP", "vtkmodules", "pueue_progress"):
        pytest.importorskip(package)
    monkeypatch.syspath_prepend(str(ROOT / "demos" / "solver"))
    import cad_generalization as comparison  # ruff: ignore[import-outside-top-level] - optional solver dependencies.

    reference = tmp_path / "reference.npz"
    np.savez(reference, energy_Nmm=1.0)
    digest = sha256(reference.read_bytes()).hexdigest()
    plan = tmp_path / "plan.json"
    plan.write_text(
        json.dumps({
            "reference_sha256": digest,
            "studies": {"confirmation": {"cases": [{"elasticity": "ligament"}]}},
        }),
    )
    output = tmp_path / "result.json"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "cad_generalization.py",
            str(plan),
            str(output),
            "--phase",
            "confirmation",
            "--ligament-reference",
            str(reference),
            "--worker",
            "0",
        ],
    )
    solve = Mock(return_value={"status": "ok"})
    monkeypatch.setattr(comparison, "_worker", solve)
    comparison.main()
    assert json.loads(output.read_bytes())["reference_sha256"] == digest
    solve.reset_mock()
    np.savez(reference, energy_Nmm=2.0)
    with pytest.raises(SystemExit) as failure:
        comparison.main()
    assert failure.value.code == 2
    solve.assert_not_called()


def test_nonfinite_sleeve_pressure_solve_records_failure(monkeypatch):
    for package in ("OCP", "gmsh", "skfem", "vtkmodules", "pueue_progress"):
        pytest.importorskip(package)
    monkeypatch.syspath_prepend(str(ROOT / "demos" / "solver"))
    from cad_sleeve_pressure import solve  # ruff: ignore[import-outside-top-level] - optional solver dependencies.
    from cad_sleeve_quadratic import evaluate  # ruff: ignore[import-outside-top-level] - optional solver dependencies.

    path = ROOT / "benchmarks/cad/corpus/stepped-sleeve.step"
    nonfinite = partial(solve, linear_solve=lambda _matrix, f: np.full_like(f, np.nan))
    result = evaluate(path, "revolution", 1.5, pressure=nonfinite)
    assert result["status"] == "failed"
    assert "nonfinite" in result["reason"]
    json.dumps(result, allow_nan=False)
