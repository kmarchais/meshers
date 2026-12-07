# Copyright (c) 2026 Kevin Marchais

"""Negative controls for the Microgen wheel audit."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "demos" / "solver"))
pytest.importorskip("microgen")
import microgen_frep
import pyvista as pv
from microgen_frep_audit import mislabeled_caps


def test_cap_tag_matches_plane_in_both_directions():
    points = np.array([[-0.5, 0, 0], [-0.5, 0.1, 0], [-0.5, 0, 0.1], [0, 0, 0]])
    faces = np.array([[0, 1, 2], [1, 2, 3]])
    assert mislabeled_caps(points, faces, np.array([1, 0]), 1e-12) == 0
    assert mislabeled_caps(points, faces, np.array([0, 1]), 1e-12) == 2


def test_readback_rejects_mixed_cells():
    points = np.vstack((np.zeros(3), np.eye(3)))
    grid = pv.UnstructuredGrid(
        {pv.CellType.TETRA: np.array([[0, 1, 2, 3]]), pv.CellType.LINE: np.array([[0, 1]])},
        points,
    )
    with pytest.raises(ValueError, match="only linear tetrahedra"):
        microgen_frep.readback(grid)


def test_inventory_continues_after_nonfinite_metric(tmp_path, monkeypatch):
    def measure(name):
        return {"status": "admitted", "metric": np.nan if name == "sphere" else 1.0}

    output = tmp_path / "inventory.json"
    monkeypatch.setattr(microgen_frep, "measure", measure)
    monkeypatch.setattr(sys, "argv", ["audit", "--suite", "inventory", "--output", str(output)])
    assert microgen_frep.main() == 1
    records = json.loads(output.read_text(encoding="utf-8"))["records"]
    assert [row["case"] for row in records] == list(microgen_frep.CASES)
    assert [row["case"] for row in records if row["status"] == "incomplete"] == ["sphere"]
