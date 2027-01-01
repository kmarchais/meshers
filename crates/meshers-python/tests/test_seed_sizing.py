# Copyright (c) 2026 Kevin Marchais

"""Drive the resolution of an existing labelled Tet4 mesh."""

import json
from functools import partial

import meshers
import numpy as np
import pytest


def clipped_box():
    fields = {"x": lambda x, _y, _z: x - 0.5, "y": lambda _x, y, _z: y - 0.75}
    seed = meshers.generate_intersection(fields, cells=4, snap=0, optimize_passes=0)
    return seed, fields


adapt = partial(
    meshers.adapt_intersection,
    bounds=(0, 1) * 3,
    seed_tolerance=1e-8,
    geometry_tolerance=1e-8,
    min_length=0.05,
    max_length=0.25,
    gradation=0.6,
    adapt_iterations=3,
    quality_guard=0.1,
    optimize_passes=1,
    max_tetrahedra=10_000,
    batch_size=32,
)


def test_seed_sizing_refines_lower_box_and_retains_physical_faces():
    seed, fields = clipped_box()
    points, tets = seed.points.copy(), seed.tetrahedra.copy()
    mesh = adapt(seed, fields, size_field=lambda _x, _y, z: np.where(z < 0.25, 0.06, 0.25))
    vertices = mesh.points[mesh.tetrahedra]
    volumes = np.linalg.det(vertices[:, 1:] - vertices[:, :1]) / 6
    centers = vertices[:, :, 2].mean(axis=1)
    assert np.median(volumes[centers < 0.25]) < 0.5 * np.median(volumes[centers > 0.75])
    assert np.min(volumes) > 0
    assert volumes.sum() == pytest.approx(0.375, abs=1e-9)
    for axis, (name, value, area) in enumerate([("x", 0.5, 0.75), ("y", 0.75, 0.5)]):
        faces = mesh.surface_for(name)
        assert len(faces) > 0
        np.testing.assert_allclose(mesh.points[faces, axis], value, atol=1e-10, rtol=0)
        a, b, c = mesh.points[faces].transpose(1, 0, 2)
        assert np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2 == pytest.approx(area)
    assert len(mesh.feature_edges) > 0
    np.testing.assert_array_equal(seed.points, points)
    np.testing.assert_array_equal(seed.tetrahedra, tets)


def test_inactive_target_preserves_default_and_respects_batch_limit():
    seed, fields = clipped_box()
    original = adapt(seed, fields)
    batches = []

    def uniform(x, _y, _z):
        batches.append(len(x))
        return np.full_like(x, 0.25)

    sized = adapt(seed, fields, size_field=uniform)
    assert 0 < max(batches) <= 32
    assert sized.diagnostics["callback_calls"] == len(batches)
    assert sized.diagnostics["evaluator"] == "mixed"
    np.testing.assert_array_equal(sized.points, original.points)
    np.testing.assert_array_equal(sized.tetrahedra, original.tetrahedra)
    np.testing.assert_array_equal(sized.constraint_masks, original.constraint_masks)


def test_compiled_length_field_matches_the_callback_on_a_second_adaptation():
    seed, fields = clipped_box()
    first = adapt(seed, fields)

    def length(_x, _y, z):
        return 0.125 + 0.125 * z

    compiled = adapt(first, fields, size_field=meshers.compile_field(length))
    callback = adapt(first, fields, size_field=length)
    assert compiled.diagnostics["evaluator"] == "compiled"
    np.testing.assert_array_equal(compiled.tetrahedra, callback.tetrahedra)
    np.testing.assert_array_equal(compiled.points, callback.points)


def test_size_field_cannot_be_ignored_or_exceed_the_budget():
    seed, fields = clipped_box()

    def fine(x, _y, _z):
        return np.full_like(x, 0.05)

    with pytest.raises(ValueError, match="size_field"):
        adapt(seed, fields, size_field=fine, adapt_iterations=0)
    with pytest.raises(meshers.MeshingError, match="max_tetrahedra"):
        adapt(seed, fields, size_field=fine, max_tetrahedra=len(seed.tetrahedra))


def test_invalid_size_batches_and_callback_errors_reach_caller():
    seed, fields = clipped_box()

    def fail(_x, _y, _z):
        msg = "indicator unavailable"
        raise ArithmeticError(msg)

    with pytest.raises(ArithmeticError, match="indicator unavailable"):
        adapt(seed, fields, size_field=fail)
    with pytest.raises(ValueError, match="wrong number"):
        adapt(seed, fields, size_field=lambda *_: np.empty(0))
    with pytest.raises(ValueError, match="nonfinite"):
        adapt(seed, fields, size_field=lambda x, *_: np.full_like(x, np.nan))
    with pytest.raises(meshers.MeshingError, match="finite positive lengths"):
        adapt(seed, fields, size_field=lambda x, *_: np.zeros_like(x))


def test_cancellation_inside_size_callback_preserves_seed():
    seed, fields = clipped_box()
    points = seed.points.copy()
    token = meshers.CancellationToken()

    def stop(x, _y, _z):
        token.cancel()
        return np.full_like(x, 0.05)

    with pytest.raises(meshers.CancelledError):
        adapt(seed, fields, size_field=stop, cancel=token)
    np.testing.assert_array_equal(seed.points, points)


def test_selected_cells_drive_an_existing_triangular_prism():
    fields = {"slope": lambda x, y, _z: x + y - 1, "lid": lambda _x, _y, z: z - 0.75}
    seed = meshers.generate_intersection(fields, cells=4, snap=0, optimize_passes=0)
    cells = seed.cells
    indicator = cells.centers[:, 2]
    target = cells.where(indicator < 0.25).size_field(0.06, outside=0.25)
    np.testing.assert_array_equal(
        target(*cells.centers.T),
        np.where(indicator < 0.25, 0.06, 0.25),
    )
    uniform = adapt(seed, fields)
    candidate = adapt(seed, fields, size_field=target)
    for mesh in (uniform, candidate):
        assert mesh.cells.signed_volumes.min() > 0
        assert mesh.cells.signed_volumes.sum() == pytest.approx(0.375, abs=1e-9)
        assert mesh.cells.mmg_quality.min() >= 0.1
        slope = mesh.points[mesh.surface_for("slope")]
        assert len(slope) > 0
        np.testing.assert_allclose(slope[:, :, :2].sum(axis=2), 1, rtol=0, atol=1e-10)
        assert len(mesh.surface_for("lid")) > 0
        np.testing.assert_allclose(mesh.points[mesh.surface_for("lid"), 2], 0.75, atol=1e-10)
    lower = candidate.cells.where(candidate.cells.centers[:, 2] < 0.25)
    upper = candidate.cells.where(candidate.cells.centers[:, 2] > 0.5)
    baseline = uniform.cells.where(uniform.cells.centers[:, 2] < 0.25)
    assert len(lower) > 2 * len(baseline)
    assert np.median(lower.signed_volumes) < 0.5 * np.median(upper.signed_volumes)


def test_adapted_seed_exports_solver_order_and_labels(tmp_path):
    pv = pytest.importorskip("pyvista")
    seed, fields = clipped_box()
    sizes = np.where(seed.cells.centers[:, 2] < 0.25, 0.06, 0.25)
    mesh = adapt(seed, fields, size_field=seed.cells.size_field(sizes, outside=0.25))
    volume = tmp_path / "adapted.vtkhdf"
    skin = tmp_path / "adapted-skin.vtkhdf"
    mesh.write_vtkhdf(volume)
    mesh.write_vtkhdf(skin, surface=True)
    restored = pv.read(volume)
    np.testing.assert_array_equal(restored.points, mesh.points)
    np.testing.assert_array_equal(restored.cell_connectivity, mesh.tetrahedra.ravel())
    np.testing.assert_allclose(restored.cell_data["Volume"], mesh.cells.signed_volumes)
    np.testing.assert_allclose(restored.cell_data["MMGQuality"], mesh.cells.mmg_quality)
    restored_skin = pv.read(skin)
    np.testing.assert_array_equal(restored_skin.cell_connectivity, mesh.surface.ravel())
    np.testing.assert_array_equal(restored_skin.cell_data["BoundaryTag"], mesh.boundary_tags)
    np.testing.assert_array_equal(
        restored_skin.point_data["SurfaceConstraints"],
        mesh.constraint_masks,
    )
    np.testing.assert_array_equal(restored_skin.field_data["FeatureEdges"], mesh.feature_edges)
    assert json.loads(restored_skin.field_data["ConstraintNamesUTF8"].tobytes()) == list(fields)
