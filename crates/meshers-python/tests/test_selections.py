# Copyright (c) 2026 Kevin Marchais

"""Select solver rows on labelled, nonperiodic tetrahedra."""

from dataclasses import replace

import numpy as np
import pytest
from test_cells import two_cells
from test_seed_sizing import adapt, clipped_box


def test_boundary_labels_and_sets_use_solver_ids():
    mesh = replace(
        two_cells(),
        boundary_tags=np.array([7, 7, 7, 11, 11, 11], dtype=np.uint32),
        constraint_names=("upper", "lower"),
        constraint_face_tags=(7, 11),
    )
    upper = mesh.faces.named("upper")
    lower = mesh.faces.tagged(11)
    np.testing.assert_array_equal(upper.connectivity, mesh.surface_for("upper"))
    np.testing.assert_array_equal((upper | lower).ids, np.arange(6))
    np.testing.assert_array_equal((mesh.faces - lower).ids, [0, 1, 2])
    np.testing.assert_array_equal((upper.nodes & lower.nodes).ids, [0, 1, 2])
    np.testing.assert_array_equal(mesh.nodes.by_ids([3, 0, 3]).ids, [0, 3])
    np.testing.assert_array_equal(mesh.cells.named("lower").ids, [1])
    np.testing.assert_array_equal(mesh.nodes.named("upper").ids, [0, 1, 2, 3])
    assert len(mesh.faces.by_ids([])) == 0
    with pytest.raises(ValueError, match="Unknown constraint"):
        mesh.faces.named("unknown")


def test_expand_crosses_faces_only():
    mesh = two_cells()
    # The third cell shares a face with the second, but only edge 0-1 with the first.
    mesh = replace(
        mesh,
        points=np.vstack([mesh.points, [0, -1, 0], [1, -1, 1]]),
        tetrahedra=np.vstack([mesh.tetrahedra, [0, 4, 1, 5], [0, 5, 1, 6]]),
    )
    first = mesh.cells.by_ids([0])
    np.testing.assert_array_equal(first.expand(layers=0).ids, [0])
    np.testing.assert_array_equal(first.expand().ids, [0, 1])
    np.testing.assert_array_equal(first.expand(layers=2).ids, [0, 1, 2])
    np.testing.assert_array_equal(first.expand(layers=50).ids, [0, 1, 2, 3])
    assert len(mesh.cells.by_ids([]).expand()) == 0
    with pytest.raises(ValueError, match="layers"):
        first.expand(layers=-1)


@pytest.mark.parametrize("ids", [[-1], [2], [True], [[0]], [1.5]])
def test_bad_row_ids(ids):
    with pytest.raises(ValueError, match="IDs"):
        two_cells().cells.by_ids(ids)


def test_selections_are_bound_to_topology_coordinates_and_labels():
    mesh = two_cells()
    first = mesh.cells.by_ids([0])
    other = replace(mesh, boundary_tags=np.ones(6, dtype=np.uint8))
    with pytest.raises(ValueError, match="association"):
        _ = first | mesh.faces
    with pytest.raises(ValueError, match="revision"):
        _ = first & other.cells
    mesh.points[0, 2] += 0.001
    with pytest.raises(ValueError, match="Stale"):
        first.size_field(0.1, outside=0.25)
    with pytest.raises(ValueError, match="Stale"):
        first.expand()


def test_solver_fields_and_explicit_reduction():
    mesh = two_cells()
    data = np.array([3, 5, 6, 8, 1.0])
    temperature = mesh.nodes.field(data, name="temperature", unit="K")
    data[:] = 0
    np.testing.assert_array_equal(temperature.on(mesh.nodes.by_ids([1, 3])), [5, 8])
    peaks = temperature.to_cells("max")
    np.testing.assert_array_equal(peaks.values, [8, 6])
    assert peaks.unit == "K"
    assert peaks.association == "cell"
    flux = mesh.faces.by_ids([0, 1, 4]).field([1, 3, 7], name="flux", unit="W/m²")
    np.testing.assert_array_equal(flux.to_cells("mean").values, [2, 7])
    np.testing.assert_array_equal(flux.to_cells("min").values, [1, 7])
    upper = peaks.where(peaks.values > 7)
    np.testing.assert_array_equal(upper.ids, [0])
    with pytest.raises(ValueError, match="association"):
        temperature.on(mesh.cells)
    with pytest.raises(ValueError, match="missing"):
        flux.on(mesh.faces)
    mesh.tetrahedra[:] = mesh.tetrahedra[::-1]
    with pytest.raises(ValueError, match="Stale"):
        temperature.to_cells("max")


def test_vector_fields_reduce_componentwise_over_selected_nodes():
    rows = two_cells().nodes.by_ids([0, 3])
    load = rows.field([[1, 2, 3], [3, 0, -3]], name="load", unit="N")
    np.testing.assert_array_equal(load.to_cells("mean").values, [[2, 1, 0], [1, 2, 3]])
    assert not load.values.flags.writeable
    for data in ([1], [1, np.inf], [[], []], [True, False], 1):
        with pytest.raises(ValueError, match="finite"):
            rows.field(data, name="load", unit="N")


def test_sizing_rejects_relabelled_seed_before_adaptation():
    seed, walls = clipped_box()
    faces = seed.faces.named("x")
    np.testing.assert_array_equal(faces.connectivity, seed.surface_for("x"))
    targets = faces.cells.size_field(0.1, outside=0.25)
    seed.boundary_tags[0] += 1
    with pytest.raises(ValueError, match="revision"):
        adapt(seed, walls, size_field=targets)


def test_invalid_boundary_owner_and_nonmanifold_adjacency():
    mesh = two_cells()
    shared = replace(mesh, surface=np.array([[0, 1, 2]]))
    with pytest.raises(ValueError, match="owner"):
        _ = shared.faces.owners
    duplicate = replace(mesh, tetrahedra=np.vstack((mesh.tetrahedra, mesh.tetrahedra[0])))
    with pytest.raises(ValueError, match="Nonmanifold"):
        duplicate.cells.by_ids([0]).expand()


def test_material_ids_cannot_alias_after_conversion():
    with pytest.raises(ValueError, match="exact float64"):
        two_cells().cells.field([2**53, 2**53 + 1], name="material", unit="1")


def test_bound_lengths_preserve_original_ids_and_units():
    mesh = two_cells()
    sizes = mesh.cells.field([0.3, 0.1], name="target", unit="mm")
    target = mesh.cells.by_ids([1]).size_field(sizes, outside=0.25)
    np.testing.assert_array_equal(target.lengths, [0.1])
    assert target.unit == "mm"
    other = replace(mesh, boundary_tags=np.ones(6, dtype=np.uint8))
    with pytest.raises(ValueError, match="revision"):
        other.cells.size_field(sizes, outside=0.25)
