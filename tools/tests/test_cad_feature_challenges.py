# Copyright (c) 2026 Kevin Marchais

"""Regression checks for solver metadata and the four crossing curves."""

from dataclasses import replace
from pathlib import Path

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
