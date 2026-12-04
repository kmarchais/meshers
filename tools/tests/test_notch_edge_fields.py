# Copyright (c) 2026 Kevin Marchais
"""Check stress sampling on curved reference cells and on opposite sides of a Tet4 face."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "demos" / "solver"))
pytest.importorskip("skfem")
pytest.importorskip("OCP")
pytest.importorskip("vtkmodules")
pytest.importorskip("pueue_progress")
pytest.importorskip("fedoo")

from cad_notch_edge_fields import _hex_samples, bending, probes, stress
from cad_notch_fedoo import _sample_tet


def test_curved_reference_reproduces_affine_physical_field():
    basis, _, _ = bending.reference_solution(3, curved=True, solve_free=bending.spsolve)
    xyz, _ = probes(power=6)
    gradient = np.array([[0.7, -0.5, 0.1], [0.2, 0, 0.3], [0.4, -0.6, 0.01]])
    nodes = basis.mesh.p.T @ gradient.T + [1, -2, 3]
    u, sigma = _hex_samples(basis.mesh, nodes, 3, xyz)
    np.testing.assert_allclose(u, xyz @ gradient.T + [1, -2, 3], atol=1e-10)
    np.testing.assert_allclose(
        sigma,
        np.broadcast_to(stress(gradient), sigma.shape),
        atol=1e-9,
    )


def test_tet4_probe_owners_resolve_discontinuous_stress():
    # The elements share z=0. Only the upper element has nonzero strain.
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1.0]])
    cells = np.array([[0, 1, 2, 3], [0, 2, 1, 4]])
    u = np.zeros_like(points)
    u[3, 0] = 0.01
    sigma = np.zeros((2, 3, 3))
    sigma[0, 0, 2] = sigma[0, 2, 0] = 5
    probes = np.array([[0.1, 0.2, -1e-8], [0.1, 0.2, 1e-8]])
    v, raw = _sample_tet(points, cells, u, sigma, probes)
    np.testing.assert_allclose(v[:, 0], [0, 1e-10], atol=1e-14)
    np.testing.assert_array_equal(raw, sigma[[1, 0]])
