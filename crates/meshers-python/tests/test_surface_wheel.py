# Copyright (c) 2026 Kevin Marchais

"""Check surface extraction in the ordinary wheel."""

import meshers
import numpy as np
import pytest


def test_strut_wall_and_caps():
    field = meshers.StrutField([[[-1, 0.5, 0.5], [2, 0.5, 0.5]]], 0.18)
    x, angle = np.meshgrid(np.linspace(0, 1, 17), np.arange(128) * np.pi / 64)
    samples = np.stack(
        (x, 0.5 + 0.18 * np.cos(angle), 0.5 + 0.18 * np.sin(angle)),
        axis=-1,
    ).reshape(-1, 3)
    mesh = meshers.generate_surface(
        field,
        cells=24,
        periodic=(True, False, False),
        reference_points=samples,
    )
    assert len(mesh.periodic_pairs[0]) > 0
    assert mesh.diagnostics["maximum_reference_error"] < 0.01
    assert mesh.diagnostics["maximum_sampled_surface_error"] < 0.01
    edges = np.concatenate([mesh.triangles[:, [i, (i + 1) % 3]] for i in range(3)])
    _, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    assert np.all(counts == 2)
    with pytest.raises(meshers.MeshingError, match="Reference wall"):
        meshers.generate_surface(field, cells=24, reference_points=np.array([[0, 0.5, 0.5]]))


def test_rectangular_linear_grid():
    field = meshers.StrutField([[[-1, 0.5, 0.5], [4, 0.5, 0.5]]], 0.18)
    mesh = meshers.generate_surface(
        field,
        bounds=(0, 3, 0, 1, 0, 1),
        cells=(72, 24, 24),
        periodic=(True, False, False),
        linear=True,
    )
    assert mesh.diagnostics["bracketed_wall_check"]
    low, high = mesh.periodic_pairs[0].T
    assert len(low) > 0
    np.testing.assert_allclose(mesh.points[low] + [3, 0, 0], mesh.points[high])
    assert mesh.diagnostics["volume"] == pytest.approx(3 * np.pi * 0.18**2, rel=0.02)
    with pytest.raises(ValueError, match="Surface cells"):
        meshers.generate_surface(field, cells=(512, 512, 512))


def test_periodic_strut_quality_cleanup():
    field = meshers.StrutField([[[-1, 0.5, 0.5], [2, 0.5, 0.5]]], 0.18)
    x, angle = np.meshgrid(np.linspace(0, 1, 17), np.arange(128) * np.pi / 64)
    samples = np.stack(
        (x, 0.5 + 0.18 * np.cos(angle), 0.5 + 0.18 * np.sin(angle)),
        axis=-1,
    ).reshape(-1, 3)
    raw = meshers.generate_surface(
        field,
        cells=24,
        periodic=(True, False, False),
        linear=True,
        reference_points=samples,
    )
    cleaned = meshers.generate_surface(
        field,
        cells=24,
        periodic=(True, False, False),
        linear=True,
        quality=True,
        reference_points=samples,
    )
    assert cleaned.diagnostics["experimental"] is False
    assert cleaned.diagnostics["bracketed_wall_check"]
    assert cleaned.diagnostics["maximum_sampled_surface_error"] < 0.01
    assert cleaned.diagnostics["maximum_reference_error"] < 0.01
    assert cleaned.diagnostics["minimum_triangle_shape"] > raw.diagnostics["minimum_triangle_shape"]
    assert len(cleaned.triangles) < len(raw.triangles)
    low, high = cleaned.periodic_pairs[0].T
    assert len(low) > 0
    np.testing.assert_allclose(cleaned.points[low] + [1, 0, 0], cleaned.points[high])


def test_particle_surface():
    builder = meshers.ParticleBuilder()
    builder.add_spheres([[0.5, 0.5, 0.5]], [0.24], [17])
    mesh = meshers.generate_surface(builder.build(), cells=24)
    assert mesh.diagnostics["volume"] == pytest.approx(4 * np.pi * 0.24**3 / 3, rel=0.02)
