# Copyright (c) 2027 Kevin Marchais

"""Check transfer against exact fields and independently computed volume integrals."""

from dataclasses import replace

import meshers
import numpy as np
import pytest
from test_cells import two_cells


def split(mesh):
    # Bisect both cells and each incident boundary triangle along the shared edge 0-1.
    def bisect(rows):
        result = []
        for row in rows:
            if 0 in row and 1 in row:
                result.extend(
                    np.where(row == endpoint, len(mesh.points), row) for endpoint in (0, 1)
                )
            else:
                result.append(row)
        return np.array(result)

    faces = bisect(mesh.surface)
    return replace(
        mesh,
        points=np.vstack([mesh.points, mesh.points[:2].mean(axis=0)]),
        tetrahedra=bisect(mesh.tetrahedra),
        surface=faces,
        boundary_tags=np.zeros(len(faces), dtype=np.uint8),
    )


def test_affine_interpolation_and_missing_points():
    mesh = two_cells()
    target = split(mesh)
    field = mesh.nodes.field(3 * mesh.points - 2, name="u", unit="mm")
    mapped = meshers.transfer(field, target, method="linear")
    assert (mapped.name, mapped.unit, mapped.revision) == ("u", "mm", target.revision)
    np.testing.assert_allclose(mapped.values, 3 * target.points - 2)
    with pytest.raises(meshers.UnmappedPointsError) as failure:
        meshers.transfer(field, replace(mesh, points=mesh.points * 2), method="linear")
    np.testing.assert_array_equal(failure.value.ids, [1, 2, 3, 4])
    mesh.points[0, 0] += 0.1
    with pytest.raises(ValueError, match="Stale"):
        meshers.transfer(field, target, method="linear")


def test_exact_midpoint_split_of_skew_cell():
    mesh = replace(
        two_cells(),
        points=np.array([[0, 0, 0], [9, -3, -4], [-4, -3, 4], [-1, 5, -2]], dtype=float),
        tetrahedra=np.array([[0, 1, 2, 3]]),
        surface=np.array([[0, 1, 3], [0, 3, 2], [1, 2, 3], [0, 2, 1]]),
        boundary_tags=np.zeros(4, dtype=np.uint8),
    )
    target = split(mesh)
    position = mesh.nodes.field(mesh.points, name="position", unit="mm")
    mapped = meshers.transfer(position, target, method="linear")
    np.testing.assert_allclose(mapped.values, target.points, atol=1e-12)
    density = mesh.cells.field([7], name="density", unit="kg/m3")
    for method in ("parent", "conservative"):
        result = meshers.transfer(density, target, method=method, parents=[0, 0])
        np.testing.assert_allclose(result.values, [7, 7])


def test_parent_and_cell_vector_integrals():
    mesh = two_cells()
    target = split(mesh)
    parents = [0, 0, 1, 1]
    field = mesh.cells.field([[2, 3], [-1, 6]], name="flux", unit="W/m2")
    for method in ("parent", "conservative"):
        result = meshers.transfer(field, target, method=method, parents=parents)
        np.testing.assert_allclose(result.values, field.values[parents])
        np.testing.assert_allclose(
            target.cells.signed_volumes @ result.values,
            mesh.cells.signed_volumes @ field.values,
        )
    with pytest.raises(ValueError, match="coverage"):
        meshers.transfer(field, target, method="parent", parents=[1, 1, 1, 1])


def test_reject_swapped_equal_volume_parents():
    mesh = two_cells()
    mesh.points[4, 2] = -1
    labels = mesh.cells.field([7, 9], name="material", unit="1")
    with pytest.raises(ValueError, match="outside"):
        meshers.transfer(labels, split(mesh), method="parent", parents=[1, 1, 0, 0])


def test_conservative_projection_preserves_integrals_by_material():
    target = two_cells()
    source = split(target)
    parents = np.array([0, 0, 1, 1])
    volumes = source.cells.signed_volumes
    overlaps = meshers.CellOverlaps.create(source, target, np.arange(4), parents, volumes)
    labels = target.cells.field([8, 9], name="material", unit="1")
    original = source.cells.field(labels.values[parents], name="material", unit="1")
    density = source.cells.field(np.arange(4), name="rho", unit="kg/m3")
    result = meshers.transfer(
        density,
        target,
        method="conservative",
        overlaps=overlaps,
        materials=(original, labels),
    )
    np.testing.assert_allclose(result.values, [0.5, 2.5])
    mixed = source.cells.field(np.ones(4), name="material", unit="1")
    with pytest.raises(ValueError, match="material"):
        meshers.transfer(
            density,
            target,
            method="conservative",
            overlaps=overlaps,
            materials=(mixed, labels),
        )
    with pytest.raises(ValueError, match="coverage"):
        meshers.CellOverlaps.create(source, target, np.arange(4), parents, volumes * 0.9)
    target.points[1] *= 2
    with pytest.raises(ValueError, match="revision"):
        meshers.transfer(density, target, method="conservative", overlaps=overlaps)


def test_remesh_rejects_bad_cells_and_periodic_images():
    seed = two_cells()
    field = seed.nodes.field(seed.points[:, 2], name="z", unit="mm")
    inverted = replace(seed, tetrahedra=seed.tetrahedra[:, [0, 2, 1, 3]])
    with pytest.raises(ValueError, match="positive"):
        meshers.transfer(field, inverted, method="linear")
    paired = replace(seed, periodic_pairs=(np.array([[0, 1]]),))
    with pytest.raises(ValueError, match="nonperiodic"):
        meshers.transfer(field, paired, method="linear")
