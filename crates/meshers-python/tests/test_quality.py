# Copyright (c) 2026 Kevin Marchais

"""Check mesh quality and the acceptance thresholds on returned elements."""

import meshers
import numpy as np
import pytest


@pytest.mark.parametrize("compiled", [True, False])
def test_smooth_periodic_union_quality_with_symmetric_tie_gradients(compiled):
    def field(x, y, z):
        a, b, c = (np.sin(np.pi * coordinate) ** 2 for coordinate in (x, y, z))

        def union(left, right):
            return np.minimum(left, right) - np.maximum(0.08 - np.abs(left - right), 0) ** 2 / 0.32

        return union(union(a + b - 0.24, b + c - 0.24), a + c - 0.24)

    mesh = meshers.generate(
        field,
        cells=24,
        periodic=(True,) * 3,
        optimize_passes=2,
        geometry_tolerance=0.1,
        compile_expression=compiled,
    )
    # The symmetric gradient must preserve the previous compiled route's quality.
    assert mesh.diagnostics["minimum_mmg_quality"] >= 0.4369917124990134 * 0.99
    assert mesh.diagnostics["sampled_surface_error"] <= 0.0034695250787026557 * 1.05


def test_optional_interior_refinement_preserves_periodic_boundary():
    options = {"cells": 4, "optimize_passes": 0, "minimum_quality": 0.1, "periodic": (True,) * 3}

    def field(x, _y, _z):
        return x * 0 - 1

    seed = meshers.generate(field, **options)
    refined = meshers.generate(field, interior_refine_nodes=20, **options)
    assert 0 < refined.diagnostics["inserted_interior_nodes"] <= 20
    np.testing.assert_array_equal(refined.points[: len(seed.points)], seed.points)
    np.testing.assert_array_equal(refined.surface, seed.surface)
    np.testing.assert_array_equal(refined.boundary_tags, seed.boundary_tags)
    for old, new in zip(seed.periodic_pairs, refined.periodic_pairs, strict=True):
        np.testing.assert_array_equal(old, new)
    assert abs(refined.diagnostics["volume"] - seed.diagnostics["volume"]) < 1e-12
    assert refined.diagnostics["minimum_mmg_quality"] >= 0.1
    bounded = meshers.generate(
        field,
        interior_refine_nodes=20,
        max_tetrahedra=len(seed.tetrahedra),
        **options,
    )
    assert bounded.diagnostics["inserted_interior_nodes"] == 0
    np.testing.assert_array_equal(bounded.points, seed.points)
    np.testing.assert_array_equal(bounded.tetrahedra, seed.tetrahedra)


def test_adaptive_interior_refinement_preserves_periodic_boundary():
    def field(x, _y, _z):
        return -1 + 0.05 * np.cos(2 * np.pi * x)

    options = {
        "cells": 4,
        "optimize_passes": 0,
        "minimum_quality": 0.1,
        "periodic": (True,) * 3,
        "adapt": True,
        "adapt_iterations": 1,
    }
    seed = meshers.generate(field, **options)
    refined = meshers.generate(field, interior_refine_nodes=20, **options)
    assert 0 < refined.diagnostics["inserted_interior_nodes"] <= 20
    np.testing.assert_array_equal(refined.points[: len(seed.points)], seed.points)
    np.testing.assert_array_equal(refined.surface, seed.surface)
    np.testing.assert_array_equal(refined.boundary_tags, seed.boundary_tags)
    for old, new in zip(seed.periodic_pairs, refined.periodic_pairs, strict=True):
        np.testing.assert_array_equal(old, new)
    assert abs(refined.diagnostics["volume"] - seed.diagnostics["volume"]) < 1e-12
    assert refined.diagnostics["minimum_mmg_quality"] >= 0.1


def test_minimum_quality_gate_and_diagnostics():
    args = {
        "bounds": (0, 1, 0, 1, 0, 0.001),
        "cells": 4,
        "optimize_passes": 0,
    }
    mesh = meshers.generate(lambda x, _y, _z: x * 0 - 1, **args)
    assert mesh.diagnostics["minimum_mmg_quality"] < 0.01
    assert mesh.diagnostics["elements_below_quality_01"] > 0
    assert mesh.diagnostics["reverted_snap_vertices"] == 0
    with pytest.raises(meshers.MeshingError, match="minimum MMG quality"):
        meshers.generate(lambda x, _y, _z: x * 0 - 1, minimum_quality=0.05, **args)
    accepted = meshers.generate(
        lambda x, _y, _z: x * 0 - 1,
        cells=4,
        optimize_passes=0,
        minimum_quality=0.05,
    )
    assert accepted.diagnostics["minimum_mmg_quality"] >= 0.05
    assert meshers.generate(lambda x, _y, _z: x * 0 + 1, cells=4, minimum_quality=1.0).diagnostics[
        "empty"
    ]


@pytest.mark.parametrize("value", [-0.1, 1.1, np.nan, np.inf])
def test_invalid_minimum_quality(value):
    with pytest.raises(ValueError, match="minimum_quality"):
        meshers.generate("gyroid", cells=4, minimum_quality=value)


@pytest.mark.parametrize("compiled", [True, False])
def test_safe_snapping_preserves_periodic_pairs(compiled):
    def sheet(x, y, z):
        a, b, c = [2 * np.pi * (2 * v + 0.125) for v in (x, y, z)]
        return abs(np.sin(a) * np.cos(b) + np.sin(b) * np.cos(c) + np.sin(c) * np.cos(a)) - 0.45

    mesh = meshers.generate(
        sheet,
        cells=16,
        periodic=(True,) * 3,
        snap=0.2,
        optimize_passes=0,
        geometry_tolerance=0.04,
        compile_expression=compiled,
    )
    assert mesh.diagnostics["reverted_snap_vertices"] > 0
    assert mesh.diagnostics["sampled_surface_error"] <= 0.04
    assert mesh.diagnostics["minimum_mmg_quality"] > 0
    for axis, pairs in enumerate(mesh.periodic_pairs):
        assert len(pairs) > 0
        shift = np.zeros(3)
        shift[axis] = 1
        np.testing.assert_allclose(
            mesh.points[pairs[:, 1]] - mesh.points[pairs[:, 0]],
            np.broadcast_to(shift, (len(pairs), 3)),
            atol=1e-10,
        )


@pytest.mark.parametrize(("slope_x", "slope_y"), [(0.13, 0.04), (0.04, 0.13)])
@pytest.mark.parametrize("compiled", [True, False])
def test_quality_repair_preserves_tilted_wall_orientation(slope_x, slope_y, compiled):
    def plane(x, y, z):
        return slope_x * x + slope_y * y - z - 0.051

    mesh = meshers.generate(
        plane,
        cells=8,
        minimum_quality=0.2,
        geometry_tolerance=0.03,
        compile_expression=compiled,
    )
    wall = mesh.surface[mesh.boundary_tags == 0]
    assert len(wall) > 0
    a, b, c = mesh.points[wall].transpose(1, 0, 2)
    assert np.all(np.cross(b - a, c - a) @ [slope_x, slope_y, -1.0] > 0)
    vertices = mesh.points[mesh.tetrahedra]
    assert np.all(np.linalg.det(vertices[:, 1:] - vertices[:, :1]) > 0)
    # The cap can retriangulate while the tagged wall stays on the exact plane.
    np.testing.assert_allclose(plane(*mesh.points[wall].reshape(-1, 3).T), 0.0, atol=1e-10)
    assert mesh.diagnostics["defeaturing_moves"] == 0
    assert mesh.diagnostics["minimum_mmg_quality"] >= 0.3


def test_curved_band_repair_preserves_both_wall_normals():
    def field(x, y, z):
        return 0.13 * x + 0.04 * y + 0.015 * x**2 - z - 0.051

    mesh = meshers.generate(
        field,
        band=(-0.25, 0),
        cells=8,
        minimum_quality=0.2,
        geometry_tolerance=0.03,
    )
    a, b, c = mesh.points[mesh.surface[mesh.boundary_tags == 0]].transpose(1, 0, 2)
    x, y, z = ((a + b + c) / 3).T
    lower = field(x, y, z) < -0.125
    assert lower.any()
    assert (~lower).any()
    normals = np.cross(b - a, c - a)
    alignment = normals[:, 0] * (0.13 + 0.03 * x) + normals[:, 1] * 0.04 - normals[:, 2]
    assert np.all(alignment[lower] < 0)
    assert np.all(alignment[~lower] > 0)
