# Copyright (c) 2026 Kevin Marchais

"""Native strut fields and periodic volume meshing."""

import meshers
import numpy as np
import pytest


@pytest.mark.parametrize("blend", [0.0, 0.03, 0.12])
def test_segment_tree_against_all_segments(blend):
    rng = np.random.default_rng(42)
    segments = rng.random((65, 2, 3))
    points = rng.uniform(-0.2, 1.2, (800, 3))
    radius = 0.07
    field = meshers.StrutField(segments, radius, blend=blend)
    a, b = segments[:, 0], segments[:, 1]
    d = b - a
    v = points[:, None] - a
    t = np.clip(np.sum(v * d, axis=2) / np.sum(d * d, axis=1), 0, 1)
    distance = np.linalg.norm(v - t[..., None] * d, axis=2) - radius
    expected = np.minimum(distance.min(axis=1), max(radius, blend))
    if blend:
        weight = np.linalg.norm(np.maximum(blend - distance, 0), axis=1)
        expected = np.where(weight > 0, blend - weight, expected)
    segments.fill(0)
    np.testing.assert_allclose(field.values(points), expected, atol=1e-14)


@pytest.mark.parametrize("adapt", [False, True])
def test_periodic_cylinder(adapt):
    field = meshers.StrutField([[[-1, 0.5, 0.5], [2, 0.5, 0.5]]], 0.18)
    np.testing.assert_allclose(field.gradient(0.5, 0.68, 0.5), [0, 1, 0])
    mesh = meshers.generate(
        field,
        cells=16,
        adapt=adapt,
        periodic=(True, False, False),
        threads=1,
        minimum_quality=0.1,
    )
    assert mesh.diagnostics["evaluator"] == "native"
    assert mesh.diagnostics["callback_calls"] == 0
    if adapt:
        assert not mesh.diagnostics["adaptation_abandoned"]
    t = mesh.points[mesh.tetrahedra]
    volumes = np.linalg.det(t[:, 1:] - t[:, :1]) / 6
    assert np.all(volumes > 0)
    assert volumes.sum() == pytest.approx(np.pi * 0.18**2, rel=0.05)
    low, high = mesh.periodic_pairs[0].T
    assert len(low) > 0
    np.testing.assert_allclose(mesh.points[low] + [1, 0, 0], mesh.points[high], atol=1e-12)


def test_invalid_fields():
    with pytest.raises(ValueError, match="shape"):
        meshers.StrutField(np.ones((2, 3, 3)), 0.1)
    with pytest.raises(ValueError, match="distinct"):
        meshers.StrutField(np.zeros((2, 2, 3)), 0.1)
    field = meshers.StrutField([[[0, 0, 0], [1, 0, 0]]], 0.1)
    with pytest.raises(ValueError, match="shape"):
        field.values(np.ones((2, 4)))
    with pytest.raises(ValueError, match="gradient"):
        meshers.generate(field, gradient=lambda x, y, z: (x, y, z))


def test_taper():
    edges = [[[0, 0, 0], [1, 0, 0]]]
    field = meshers.StrutField(edges, [[0.1, 0.3]])
    expected = np.sqrt(1 - 0.2**2)
    np.testing.assert_allclose(field.values([[0.5, 0.2, 0]]), [0.2 * expected - 0.2])
    np.testing.assert_allclose(field.gradient(0.5, 0.2, 0), [-0.2, expected, 0])
    np.testing.assert_allclose(field.values([[1.25, 0, 0]]), [-0.05])
    with pytest.raises(ValueError, match="radii"):
        meshers.StrutField(edges, [[0.1, -0.1]])


def test_taper_blend_and_images():
    segments = np.array([[[0, 0, 0], [0, 1, 0]], [[0, 0, 0], [0, 0, 1]]])
    shift = np.array([1, 0, 0])
    radii = [[0.1, 0.3], [0.12, 0.08]]
    field = meshers.StrutField(
        np.concatenate([segments, segments + shift]),
        radii * 2,
        blend=0.1,
    )
    point = np.array([0.0, 0.09, 0.07])
    np.testing.assert_allclose(field.values([point]), field.values([point + shift]))
    step = np.eye(3) * 1e-6
    diff = (field.values(point + step) - field.values(point - step)) / 2e-6
    np.testing.assert_allclose(field.gradient(*point), diff, atol=1e-8)
    np.testing.assert_array_equal(field.values(point + step), field.values(point + step))
