# Copyright (c) 2026 Kevin Marchais

"""Tests for linear conforming grain partitions."""

from collections import defaultdict
from dataclasses import replace
from itertools import combinations, permutations

import meshers
import numpy as np
import pytest


def cube():
    points = np.array(list(np.ndindex(2, 2, 2)), dtype=np.float64)
    tets = []
    for a, b, c in permutations([4, 2, 1]):
        t = [0, a, a + b, a + b + c]
        if np.linalg.det(points[t][1:]) < 0:
            t[1], t[2] = t[2], t[1]
        tets.append(t)
    faces = owners(tets)
    surface = np.array(
        [face for face, incident in faces.items() if len(incident) == 1],
        dtype=np.int64,
    )
    xyz = points[surface]
    axes = np.argmin(np.ptp(xyz, axis=1), axis=1)
    tags = 1 + 2 * axes + xyz[np.arange(len(surface)), 0, axes]
    return meshers.Mesh(
        points,
        np.array(tets, dtype=np.int64),
        surface,
        tags.astype(np.uint8),
        (),
        {},
    )


def owners(cells):
    result = defaultdict(list)
    for i, t in enumerate(cells):
        for face in combinations(sorted(t), 3):
            result[face].append(i)
    return result


def check_partition(m, sites, weights):
    xyz = m.points[m.tetrahedra]
    volumes = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
    assert np.all(volumes > 0)
    power = np.sum((m.points[:, None] - sites) ** 2, axis=-1) - weights
    assigned = power[m.tetrahedra, m.regions[:, None]]
    np.testing.assert_allclose(assigned, power.min(axis=1)[m.tetrahedra], atol=1e-12)
    exterior = {tuple(sorted(face)) for face in m.surface}
    interfaces = {
        tuple(sorted(face)): tuple(pair)
        for face, pair in zip(m.interfaces, m.interface_regions, strict=True)
    }
    assert len(interfaces) == len(m.interfaces)
    for face, cells in owners(m.tetrahedra).items():
        if len(cells) == 1:
            exterior.remove(face)
        else:
            assert len(cells) == 2
            a, b = sorted(m.regions[cells])
            if a != b:
                assert interfaces.pop(face) == (a, b)
    assert not exterior
    assert not interfaces
    for face, tag in zip(m.surface, m.boundary_tags, strict=True):
        if tag == 0:
            continue
        axis, side = divmod(int(tag) - 1, 2)
        np.testing.assert_allclose(m.points[face, axis], side, atol=1e-13)
    return np.bincount(m.regions, weights=volumes)


@pytest.mark.parametrize("budget", [None, 0.0, 0.05])
def test_weighted_cut(budget):
    sites = np.array([[0, 0, 0], [1, 0, 0]])
    weights = np.array([0.0, 0.5])
    m = meshers.partition_laguerre(cube(), sites, weights, max_surface_displacement=budget)
    np.testing.assert_allclose(check_partition(m, sites, weights), [0.25, 0.75])
    a, b, c = np.moveaxis(m.points[m.interfaces], 1, 0)
    assert np.all(np.cross(b - a, c - a)[:, 0] > 0)


def test_ties_on_diagonals_and_eight_way_junction():
    box = cube()
    m = meshers.partition_laguerre(box, box.points)
    np.testing.assert_allclose(check_partition(m, box.points, 0), np.full(8, 0.125))
    assert np.count_nonzero(np.all(np.isclose(m.points, 0.5), axis=1)) == 1


def test_oblique_multigrain_cut():
    sites = np.random.default_rng(42).random((14, 3))
    exact = meshers.partition_laguerre(cube(), sites)
    reference = check_partition(exact, sites, 0)
    assert reference.sum() == pytest.approx(1.0)
    improved = meshers.partition_laguerre(cube(), sites, max_surface_displacement=0.1)
    actual = check_partition(improved, sites, 0)
    assert len(improved.tetrahedra) < len(exact.tetrahedra)
    np.testing.assert_allclose(actual, reference, atol=1e-12)


def test_oblique_gyroid_interface():
    sheet = meshers.generate("gyroid", band=(-0.1, 0.1), cells=24, threads=1)
    # Equal power on x + 0.31 y - 0.18 z = 0.535.
    direction = np.array([1.0, 0.31, -0.18])
    middle = np.array([0.47, 0.5, 0.5])
    sites = middle + np.array([[-0.2], [0.2]]) * direction
    result = meshers.partition_laguerre(sheet, sites)
    volumes = check_partition(result, sites, 0)
    assert len(result.interfaces) > 0
    np.testing.assert_allclose(result.points[result.interfaces] @ direction, 0.535, atol=1e-12)
    xyz = sheet.points[sheet.tetrahedra]
    original = np.linalg.det(xyz[:, 1:] - xyz[:, :1]).sum() / 6
    assert volumes.sum() == pytest.approx(original, abs=1e-13)


def test_invalid_partition():
    box = cube()
    with pytest.raises(ValueError, match="nonperiodic"):
        meshers.partition_laguerre(replace(box, periodic_pairs=(np.array([[0, 4]]),)), box.points)
    with pytest.raises(ValueError, match="displacement"):
        meshers.partition_laguerre(box, box.points, max_surface_displacement=-1)
    with pytest.raises(ValueError, match="distinct"):
        meshers.partition_laguerre(box, np.zeros((2, 3)))
    with pytest.raises(ValueError, match="weight"):
        meshers.partition_laguerre(box, box.points, [1])
    with pytest.raises(ValueError, match="coordinates"):
        meshers.partition_laguerre(box, np.zeros((2, 4)))
    with pytest.raises(ValueError, match="linear"):
        meshers.partition_laguerre(
            replace(box, tetrahedra=np.zeros((1, 10), dtype=np.int64)),
            box.points,
        )


@pytest.mark.parametrize("weight", [0.0, 0.05])
@pytest.mark.parametrize("budget", [None, 0.01])
def test_periodic_slab(weight, budget):
    m = meshers.partition_laguerre(
        cube(),
        [[0.1, 0.5, 0.5], [0.6, 0.5, 0.5]],
        [weight, 0],
        periodic=(True, False, False),
        max_surface_displacement=budget,
    )
    xyz = m.points[m.tetrahedra]
    volumes = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
    assert np.all(volumes > 0)
    np.testing.assert_allclose(
        np.bincount(m.regions, weights=volumes),
        [0.5 + 2 * weight, 0.5 - 2 * weight],
    )
    a, b, c = np.moveaxis(m.points[m.interfaces], 1, 0)
    np.testing.assert_allclose(
        a[:, 0],
        np.where(np.cross(b - a, c - a)[:, 0] > 0, 0.35 + weight, 0.85 - weight),
    )
    assert np.all(m.interface_regions == [0, 1])
    assert [len(v) for v in m.periodic_pairs] == [4, 0, 0]
    assert set(m.boundary_tags) == set(range(1, 7))


def test_unused_point_cannot_change_period():
    box = cube()
    mesh = replace(box, points=np.vstack((box.points, [10, 0.5, 0.5])))
    sites = [[0.1, 0.5, 0.5], [0.6, 0.5, 0.5]]
    with pytest.raises(ValueError, match="all points"):
        meshers.partition_laguerre(mesh, sites, periodic=(True, False, False))
    ordinary = meshers.partition_laguerre(mesh, sites)
    np.testing.assert_array_equal(ordinary.regions, meshers.partition_laguerre(box, sites).regions)


def test_periodic_gyroid():
    seed = meshers.generate("gyroid", band=(-0.25, 0.25), cells=16, periodic=(True,) * 3, threads=1)
    sites = np.random.default_rng(42).random((5, 3))
    m = meshers.partition_laguerre(seed, sites)
    for k, pairs in enumerate(m.periodic_pairs):
        assert len(pairs) > len(seed.periodic_pairs[k])
        image = dict(pairs)
        low = {tuple(sorted(image[i] for i in f)) for f in m.surface if all(i in image for i in f)}
        high = {tuple(sorted(f)) for f in m.surface if np.all(m.points[f, k] == 1)}
        assert low == high
    delta = m.points[:, None] - sites
    power = np.sum((delta - np.rint(delta)) ** 2, axis=2)
    np.testing.assert_allclose(
        power[m.tetrahedra, m.regions[:, None]],
        power.min(axis=1)[m.tetrahedra],
        atol=1e-12,
    )


def test_quality_target():
    sites = np.random.default_rng(42).random((14, 3))
    exact = meshers.partition_laguerre(cube(), sites)
    result = meshers.partition_laguerre(cube(), sites, quality_target=0.2, require_target=False)
    before, after = exact.quality(), result.quality()
    assert after["below_threshold"] < before["below_threshold"]
    assert after["minimum_signed_volume"] > 0
    assert after["minimum_mean_ratio"] >= before["minimum_mean_ratio"]
    assert not np.array_equal(result.tetrahedra, exact.tetrahedra)
    np.testing.assert_array_equal(result.points, exact.points)
    np.testing.assert_array_equal(result.surface, exact.surface)
    np.testing.assert_allclose(
        check_partition(result, sites, 0),
        before["grain_volumes"],
        atol=1e-13,
    )
    with pytest.raises(meshers.MeshingError, match="worst cell"):
        meshers.partition_laguerre(cube(), sites, quality_target=1)
    with pytest.raises(ValueError, match="mean ratio"):
        meshers.partition_laguerre(cube(), sites, quality_target=0)


def test_schwarz_p_meets_quality_target():
    seed = meshers.generate("schwarz_p", band=(-0.2, 0.2), cells=24, threads=1)
    sites = np.random.default_rng(123).random((15, 3))
    m = meshers.partition_laguerre(
        seed,
        sites,
        max_surface_displacement=0.01,
        quality_target=0.2,
        require_target=True,
    )
    report = m.quality(0.2)
    assert report["below_threshold"] == 0
    assert report["minimum_mean_ratio"] >= 0.2
    assert report["minimum_signed_volume"] > 0
    check_partition(m, sites, 0)


def test_periodic_gyroid_quality_improvement():
    seed = meshers.generate("gyroid", band=(-0.25, 0.25), cells=16, periodic=(True,) * 3, threads=1)
    sites = np.random.default_rng(42).random((5, 3))
    exact = meshers.partition_laguerre(seed, sites)
    m = meshers.partition_laguerre(
        seed,
        sites,
        max_surface_displacement=0.01,
        quality_target=0.2,
        require_target=False,
    )
    before, after = exact.quality(0.2), m.quality(0.2)
    assert after["below_threshold"] < before["below_threshold"] / 5
    assert after["minimum_mean_ratio"] > before["minimum_mean_ratio"]
    assert after["minimum_signed_volume"] > 0
    for k, pairs in enumerate(m.periodic_pairs):
        assert len(pairs) > len(seed.periodic_pairs[k])
        image = dict(pairs)
        low = {tuple(sorted(image[i] for i in f)) for f in m.surface if all(i in image for i in f)}
        high = {tuple(sorted(f)) for f in m.surface if np.all(m.points[f, k] == 1)}
        assert low == high
    delta = m.points[:, None] - sites
    power = np.sum((delta - np.rint(delta)) ** 2, axis=2)
    np.testing.assert_allclose(
        power[m.tetrahedra, m.regions[:, None]],
        power.min(axis=1)[m.tetrahedra],
        atol=1e-12,
    )


def test_quality_includes_empty_grains():
    sites = np.array([[x, 0.5, 0.5] for x in (0.25, 0.4, 0.75, 0.9)])
    mesh = meshers.partition_laguerre(cube(), sites, np.array([0.0, -10.0, 0.0, -10.0]))
    np.testing.assert_allclose(mesh.quality()["grain_volumes"], [0.5, 0, 0.5, 0])
