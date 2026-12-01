# Copyright (c) 2026 Kevin Marchais

"""Check a known slot across a fan cell and an out-of-cell shell vertex."""

import numpy as np
import pytest

pytest.importorskip("OCP")
pytest.importorskip("scipy")
pytest.importorskip("vtkmodules")
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeSphere
from OCP.gp import gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer

from tools.cad_corpus import _audit, _inspect
from tools.cad_partition import FAN, _cad_clearance, _cell, _generate


@pytest.mark.skipif(not FAN.is_file(), reason="Build the experimental CAD fan executable")
def test_slot_separates_fans_in_one_cell(tmp_path):
    block = BRepPrimAPI_MakeBox(20, 10, 5).Shape()
    slot = BRepPrimAPI_MakeBox(gp_Pnt(9, 4, -1), 2, 7, 7).Shape()
    writer = STEPControl_Writer()
    assert writer.Transfer(BRepAlgoAPI_Cut(block, slot).Shape(), STEPControl_AsIs) == IFSelect_RetDone
    path = tmp_path / "slot.step"
    assert writer.Write(str(path)) == IFSelect_RetDone
    cad = _inspect(path)
    row = {}
    arrays = _generate(path, cad, 5, 0.04, row)
    # Three rows along the slot and five layers through the thickness.
    pairs = row["cooccupied_cell_pairs"]
    assert len(pairs) == 15
    for pair in pairs:
        assert 1.999 < pair["cad_box_gap_lower_bound_mm"] <= 2
        assert "cad_gap_mm" not in pair
        assert pair["fan_box_gap_mm"] == pytest.approx(2)
    audit = _audit(path, cad, arrays)
    assert audit["status"] == "ok"
    assert audit["component_signed_volumes_mm3"] == pytest.approx([940])


def test_crossing_still_rejects():
    grid = np.array([[0, 0, 0], [1, 1, 1]])
    vertices = np.array([[[0, 0, 0], [1, 1, 1.000006], [0, 1, 0]]])
    with pytest.raises(ValueError, match="crosses its z cell bound"):
        _cell(grid, np.full(3, 0.5), vertices)


def test_overlapping_cad_boxes_use_exact_distance():
    first = BRepPrimAPI_MakeSphere(1).Solid()
    second = BRepPrimAPI_MakeSphere(gp_Pnt(1.5, 1.5, 0), 1).Solid()
    clearance = _cad_clearance(first, second)
    assert clearance["cad_box_gap_lower_bound_mm"] < 0
    assert clearance["cad_gap_mm"] == pytest.approx(np.sqrt(4.5) - 2)


@pytest.mark.parametrize("difference", [0.0, 1e-8, 1e-4])
def test_partition_frame_rotates_with_nearly_square_box(difference):
    from demos.solver.cad_tube_frame import FRAME, ORIGIN
    from tools.cad_partition import _partition_frame, _place

    solid = BRepPrimAPI_MakeBox(5, 5 + difference, 2).Solid()
    center, axes, moments = _partition_frame(solid)
    moved, _ = _place(solid, [], ORIGIN, FRAME.T)
    new_center, new_axes, new_moments = _partition_frame(moved)
    np.testing.assert_allclose(new_center, (center - ORIGIN) @ FRAME, atol=1e-9)
    np.testing.assert_allclose(new_moments, moments, rtol=1e-10)
    np.testing.assert_allclose(new_axes, axes @ FRAME, atol=1e-8)
    np.testing.assert_allclose(np.linalg.det(new_axes), 1, atol=1e-12)
