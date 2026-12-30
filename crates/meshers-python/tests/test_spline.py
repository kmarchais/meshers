# Copyright (c) 2026 Kevin Marchais

"""Periodic spline coefficients, derivatives and volume meshing."""

from collections.abc import Callable
from itertools import starmap

import meshers
import numpy as np
import pytest


def test_periodic_basis_and_gradient():
    # The separable response to one coefficient is the centered cardinal spline.
    grid = np.zeros((8, 8, 8))
    grid[0, 2, 5] = 1
    spline = meshers.PeriodicSplineField(grid.transpose(2, 1, 0))
    grid.fill(0)
    rng = np.random.default_rng(42)
    knots = rng.uniform(-2, 2, (200, 3))
    points = (knots + np.array([5, 2, 0])) / 8 + np.array([1, -2, 0])
    r = np.abs(knots)
    basis = np.where(r < 1, 4 - 6 * r**2 + 3 * r**3, (2 - r) ** 3) / 6
    derivative = np.where(r < 1, -2 * r + 1.5 * r**2, -0.5 * (2 - r) ** 2)
    derivative *= 8 * np.sign(knots)
    expected = derivative * np.roll(basis, 1, axis=1) * np.roll(basis, 2, axis=1)
    np.testing.assert_allclose(spline.values(points), basis.prod(axis=1), atol=2e-15, rtol=0)
    np.testing.assert_allclose(list(starmap(spline.gradient, points)), expected, atol=3e-14, rtol=0)


def test_spline_periodic_caps():
    x, y, z = np.indices((8, 8, 8)) * (np.pi / 4)
    spline = meshers.PeriodicSplineField(np.cos(x) + np.cos(y) + np.cos(z) - 0.3)

    def generate(threads):
        return meshers.generate(
            spline,
            cells=10,
            periodic=(True, True, True),
            geometry_tolerance=0.04,
            threads=threads,
        )

    mesh = generate(None)
    serial = generate(1)
    assert mesh.diagnostics["evaluator"] == "native"
    np.testing.assert_array_equal(mesh.points, serial.points)
    np.testing.assert_array_equal(mesh.tetrahedra, serial.tetrahedra)
    for axis, pairs in enumerate(mesh.periodic_pairs):
        assert len(pairs) > 0
        a, b = mesh.points[pairs.T]
        np.testing.assert_allclose(np.abs(b - a), np.tile(np.eye(3)[axis], (len(a), 1)), atol=1e-14)
        np.testing.assert_array_equal(spline.values(a), spline.values(b))


def test_spline_validation():
    for invalid in (np.empty((0, 0, 0)), np.ones((2, 3, 4)), np.full((2, 2, 2), np.nan)):
        with pytest.raises(ValueError, match="cubic"):
            meshers.PeriodicSplineField(invalid)
    spline = meshers.PeriodicSplineField([[[1]]])
    np.testing.assert_allclose(spline.values([[0.7, -0.1, 1]]), [1])
    assert np.isnan(spline.values([[0, np.inf, 0]])[0])
    with pytest.raises(ValueError, match="gradient"):
        meshers.generate(spline, cells=4, gradient=lambda x, y, z: np.column_stack((x, y, z)))


@pytest.mark.parametrize(
    ("bad_output", "message"),
    [
        ("count", "expected one 3D wall point"),
        ("nan", "invalid projected wall point"),
        ("off_wall", "invalid projected wall point"),
    ],
)
def test_reject_invalid_wall_search(bad_output, message):
    x, y, z = np.indices((8, 8, 8)) * (np.pi / 4)

    def prepare(padded, size, scale, *topology: np.ndarray):
        rings, cells, faces = topology
        assert len(padded) == (size + 3) ** 3
        assert scale > 0
        assert len(cells) % 4 == 0
        assert len(faces) % 3 == 0

        def propose(points, ids, *_settings: float):
            active = rings.reshape(-1, 5)[ids]
            assert np.all(active[:, 4] > active[:, 3])
            positions = points.reshape(-1, 3)[active[:, 0]]
            if bad_output == "count":
                return positions[:-1]
            positions[0] = np.nan if bad_output == "nan" else 0.5
            return positions

        return propose

    field = meshers.PeriodicSplineField(
        np.cos(x) + np.cos(y) + np.cos(z) - 0.3,
        wall_search=prepare,
    )
    with pytest.raises(meshers.MeshingError, match=message):
        meshers.generate(field, cells=10, periodic=(True,) * 3, threads=2, geometry_tolerance=0.04)


@pytest.mark.parametrize(
    ("stage", "message"),
    [
        ("crossings", "invalid crossing positions"),
        ("face_mates", "invalid half-face count"),
        ("coverage", "invalid coverage samples"),
    ],
)
def test_invalid_bulk_spline_result(stage, message):
    x, y, z = np.indices((8, 8, 8)) * (np.pi / 4)

    def prepare(*_args: object):
        pytest.fail("No wall proposals when optimize_passes is zero")

    def invalid(*args: object):
        if stage == "crossings":
            return np.full((np.asarray(args[-1]).size // 8, 3), np.nan)
        if stage == "coverage":
            return np.full(np.prod(np.asarray(args[-1])), np.nan, dtype=np.float32)
        return np.empty(0, dtype=np.int32)

    setattr(prepare, stage, invalid)
    field = meshers.PeriodicSplineField(
        np.cos(x) + np.cos(y) + np.cos(z) - 0.3,
        wall_search=prepare,
    )
    with pytest.raises(meshers.MeshingError, match=message):
        meshers.generate(
            field,
            cells=10,
            periodic=(True,) * 3,
            threads=2,
            optimize_passes=0,
            geometry_tolerance=0.04,
        )


def test_wall_search_after_hidden_gap_refinement():
    # Two spheres separated by 0.03 in a lattice with step 1/12.
    x, y, z = np.indices((48, 48, 48)) / 48 - 0.5
    coefficients = np.sqrt((np.abs(x) - 0.215) ** 2 + y**2 + z**2) - 0.2
    calls = []

    def prepare(_padded, _size, _scale, *topology: np.ndarray):
        owners = topology[0].reshape(-1, 5)[:, 0]

        def keep_wall(points, ids, *_settings: float):
            calls.append(len(ids))
            return points.reshape(-1, 3)[owners[ids]]

        return keep_wall

    field = meshers.PeriodicSplineField(coefficients, wall_search=prepare)
    mesh = meshers.generate(
        field,
        cells=12,
        periodic=(True,) * 3,
        threads=2,
        expected_components=2,
        geometry_tolerance=0.02,
    )
    assert calls
    assert mesh.diagnostics["refined_lattice_edges"] > 0
    positions = mesh.points[mesh.tetrahedra, 0]
    assert np.all((positions.max(axis=1) <= 0.5) | (positions.min(axis=1) >= 0.5))


@pytest.mark.parametrize("invalid", [np.nan, 1.01])
def test_device_vertex_guards(invalid):
    class Backend:
        def __call__(self, *_args: object) -> Callable:
            pytest.fail("expected the vertex engine")

        @staticmethod
        def prepare_vertices(_padded, _size, _scale, topology, checks) -> Callable:
            rings, cells, faces, incidence = topology
            assert checks == (0.9 * 0.04, True)
            assert all(a.dtype == np.int32 for a in topology)
            owners, start, end, first, last = rings.reshape(-1, 5).T
            np.testing.assert_array_equal(
                (cells.reshape(-1, 4)[incidence] == np.repeat(owners, end - start)[:, None]).sum(
                    axis=1,
                ),
                1,
            )
            assert len(faces) == 3 * last[-1]
            assert np.any((end > start) & (last == first))

            class Engine:
                interior_fraction = 1.0

                def __call__(self, points, ids, *_settings: float) -> np.ndarray:
                    moved = points.reshape(-1, 3)[owners[ids]]
                    assert np.all((moved > 0) & (moved < 1))
                    moved[0, 0] = invalid
                    return moved

            return Engine()

    x, y, z = np.indices((8, 8, 8)) * (np.pi / 4)
    field = meshers.PeriodicSplineField(
        np.cos(x) + np.cos(y) + np.cos(z) - 0.3,
        wall_search=Backend(),
    )
    with pytest.raises(meshers.MeshingError, match="invalid device vertex position"):
        meshers.generate(
            field,
            cells=10,
            periodic=(True,) * 3,
            threads=2,
            geometry_tolerance=0.04,
            minimum_quality=0.1,
        )
