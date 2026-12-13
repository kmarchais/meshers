# Copyright (c) 2026 Kevin Marchais

"""Native particle ownership and patch labels in the wheel."""

import meshers
import numpy as np
import pytest


def test_spheres():
    builder = meshers.ParticleBuilder()
    builder.add_spheres([[0.05, 0.5, 0.5]], [0.2], [17])
    builder.set_periodic([[0, 0, 0], [1, 1, 1]], [True, False, False])
    field = builder.build()
    values, ids = field.nearest([[0.95, 0.5, 0.5], [1.05, 0.5, 0.5]])
    np.testing.assert_allclose(values, [-0.1, -0.2])
    assert ids == [17, 17]
    m = meshers.generate(field, cells=16, periodic=(True, False, False), threads=1)
    assert m.diagnostics["evaluator"] == "native"
    assert len(m.periodic_pairs[0]) > 0


def test_grid():
    builder = meshers.ParticleBuilder()
    samples = np.ones((3, 3, 3))
    samples[1, 1, 1] = -1
    shape = builder.add_shape(samples, [-1] * 3, [1] * 3)
    builder.add_instances(shape, [np.eye(3)], [[2, 0, 0]], [19])
    field = builder.build()
    assert field.nearest([[2, 0, 0]]) == ([-1], [19])
    assert field.nearest([[100, 0, 0]]) == ([field.reach], [meshers.NO_PARTICLE])


def test_patch_labels():
    pts = np.array([[0.0, 0, 0], [1.0, 0, 0], [1.0, 1, 0], [0.0, 1, 0]])
    result = meshers.remesh_patches(pts, [[0, 1, 2], [0, 2, 3]], [7, 11], 0.25)
    assert set(result["patches"]) == {7, 11}
    assert len(result["triangles"]) == len(result["patches"])
    assert result["diagnostics"]["maximum_coverage_error"] == pytest.approx(0)
    assert result["diagnostics"]["maximum_error"] == pytest.approx(0)
    assert result["diagnostics"]["volume"] is None
