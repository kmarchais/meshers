# Copyright (c) 2026 Kevin Marchais

"""Inspect Tet4 cells and select them in the solver's original row order."""

from dataclasses import replace

import meshers
import numpy as np
import pytest


def two_cells() -> meshers.Mesh:
    # Two right tetrahedra on opposite sides of the z=0 face.
    return meshers.Mesh(
        points=np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -2.0]]),
        tetrahedra=np.array([[0, 1, 2, 3], [0, 2, 1, 4]], dtype=np.int64),
        surface=np.array([[0, 1, 3], [0, 3, 2], [1, 2, 3], [0, 2, 4], [0, 4, 1], [2, 1, 4]]),
        boundary_tags=np.zeros(6, dtype=np.uint8),
        periodic_pairs=(),
        diagnostics={},
    )


def test_inspect_and_select_in_original_order():
    mesh = two_cells()
    cells = mesh.cells
    np.testing.assert_allclose(cells.centers, [[0.25, 0.25, 0.25], [0.25, 0.25, -0.5]])
    np.testing.assert_allclose(cells.signed_volumes, [1 / 6, 1 / 3])
    assert cells.mmg_quality[0] == pytest.approx(4 * np.sqrt(3) / 9)
    indicator = np.array([0.1, 0.5])
    hot = cells.where(indicator > 0.3)
    np.testing.assert_array_equal(hot.ids, [1])
    np.testing.assert_array_equal(hot.node_ids, [0, 1, 2, 4])
    np.testing.assert_allclose(hot.signed_volumes, [1 / 3])
    np.testing.assert_array_equal(hot.where([True]).ids, [1])
    assert len(cells.where(indicator > 1)) == 0


def test_inspection_uses_current_coordinates_and_rejects_tet10():
    mesh = two_cells()
    cells = mesh.cells
    mesh.points[3, 2] = -1
    assert cells.signed_volumes[0] == pytest.approx(-1 / 6)
    assert cells.mmg_quality[0] < 0
    curved = replace(mesh, tetrahedra=np.zeros((1, 10), dtype=np.int64))
    with pytest.raises(ValueError, match="Tet4"):
        _ = curved.cells


@pytest.mark.parametrize("mask", [[True], [0, 1], [[True, False]]])
def test_selection_rejects_mismatched_solver_arrays(mask):
    with pytest.raises(ValueError, match="one boolean"):
        two_cells().cells.where(mask)


def test_cell_lengths_are_a_spatial_snapshot_with_explicit_exterior():
    mesh = two_cells()
    lengths = np.array([0.3, 0.1])
    size = mesh.cells.size_field(lengths, outside=0.5)
    lengths[:] = 1
    mesh.points[:] = 0
    # Probe interiors, shared face, shared vertex and outside the right tetrahedra.
    x = np.array([0.1, 0.1, 0.25, 0, 0.8])
    z = np.array([0.3, -0.5, 0, 0, 0.1])
    np.testing.assert_array_equal(size(x, x, z), [0.3, 0.1, 0.1, 0.1, 0.5])


@pytest.mark.parametrize("lengths", [[0.1], [0.1, 0], np.nan, -0.5, np.inf, [[0.1], [0.5]]])
def test_bad_cell_lengths_are_rejected(lengths):
    with pytest.raises(ValueError, match="length"):
        two_cells().cells.size_field(lengths, outside=0.25)


@pytest.mark.parametrize("lengths", [True, ["1", "2"], np.array([1 + 2j, 2 + 3j])])
def test_lengths_require_real_numeric_data(lengths):
    with pytest.raises(ValueError, match="real"):
        two_cells().cells.size_field(lengths, outside=0.25)


def test_size_field_rejects_empty_selection_invalid_cells_and_exterior():
    mesh = two_cells()
    with pytest.raises(ValueError, match="nonempty"):
        mesh.cells.where([False, False]).size_field(0.1, outside=0.5)
    with pytest.raises(ValueError, match="positive"):
        mesh.cells.size_field(0.1, outside=0)
    mesh.points[3, 2] = -1
    with pytest.raises(ValueError, match="positive Tet4"):
        mesh.cells.size_field(0.1, outside=0.25)
    mesh.tetrahedra[0, 3] = -1
    with pytest.raises(ValueError, match="out of bounds"):
        mesh.cells.size_field(0.1, outside=0.25)


def test_cell_field_rejects_bad_query_coordinates():
    size = two_cells().cells.size_field(0.1, outside=0.5)
    x = np.zeros(2)
    with pytest.raises(ValueError, match="coordinate lengths"):
        size(x, x[:1], x)
    with pytest.raises(ValueError, match="nonfinite"):
        size(x, x, np.array([0, np.inf]))
