# Copyright (c) 2026 Kevin Marchais

"""Check the Lamé benchmark with a polar mesh built independently of both CAD meshers."""

import numpy as np
import pytest

pytest.importorskip("scipy")
from demos.solver.cad_tube import solve_tube


def _cap_triangles(sectors, radial_intervals):
    base = []
    for i in range(radial_intervals):
        for j in range(sectors):
            a, b = i * sectors + j, i * sectors + (j + 1) % sectors
            base.extend(((a, a + sectors, b + sectors), (a, b + sectors, b)))
    return base


def _annulus(sectors, radial_intervals, layers):
    angle = 0.137 + np.arange(sectors) * 2 * np.pi / sectors
    radius = np.linspace(3, 5, radial_intervals + 1)[:, None]
    xy = np.column_stack(((radius * np.cos(angle)).ravel(), (radius * np.sin(angle)).ravel()))
    n = len(xy)
    points = np.vstack([
        np.column_stack((xy, np.full(n, z))) for z in np.linspace(0, 4, layers + 1)
    ])
    faces = []
    tags = []
    cells = []
    for tri in _cap_triangles(sectors, radial_intervals):
        faces.extend((tri, np.array(tri) + layers * n))
        tags.extend((61, 299))
        for layer in range(layers):
            i, j, k = np.sort(tri) + layer * n
            cells.extend(((i, j, k, k + n), (i, j, j + n, k + n), (i, i + n, j + n, k + n)))
    for ring, tag in ((0, 4007), (radial_intervals, 2)):
        for layer in range(layers):
            for j in range(sectors):
                lo, hi = np.sort([j, (j + 1) % sectors]) + ring * sectors + layer * n
                faces.extend(((lo, hi, hi + n), (lo, hi + n, lo + n)))
                tags.extend((tag, tag))
    cells = np.array(cells)
    vertices = points[cells]
    flip = np.linalg.det(vertices[:, 1:] - vertices[:, :1]) < 0
    cells[flip] = cells[flip][:, [1, 0, 2, 3]]
    order = np.random.default_rng(42).permutation(len(faces))
    return points, cells, np.array(faces)[order], np.array(tags)[order]


def test_bore_volume_converges_on_a_rotated_mesh():
    coarse = solve_tube(*_annulus(12, 2, 1))
    fine = solve_tube(*_annulus(64, 6, 2))
    assert not coarse["accepted"]
    assert fine["accepted"]
    # Independent substitution into the plane-strain displacement gives
    # u(3) = 0.0069140625 mm and swept volume = 531*pi/3200 mm³.
    reference = 531 * np.pi / 3200
    assert fine["reference_bore_volume_change_mm3"] == pytest.approx(reference)
    assert fine["bore_volume_change_mm3"] == pytest.approx(reference, rel=0.01)
    assert 0 < fine["relative_error"] < coarse["relative_error"]
    assert fine["absolute_residual_n"] <= 1e-8
    assert fine["free_dofs"] == 3 * fine["nodes"] - 2 * 64 * 7 - 3
    assert fine["boundary_tags"] == {"bottom": 61, "top": 299, "inner": 4007, "outer": 2}


def test_incomplete_or_mixed_boundary_is_rejected():
    points, tets, faces, tags = _annulus(8, 1, 1)
    with pytest.raises(ValueError, match="entire tetrahedral exterior"):
        solve_tube(points, tets, faces[1:], tags[1:])
    tags[np.flatnonzero(tags == 4007)[0]] = 2
    with pytest.raises(ValueError, match="complete inner patch"):
        solve_tube(points, tets, faces, tags)


def test_inverted_tetrahedron_is_rejected():
    points, cells, faces, tags = _annulus(8, 1, 1)
    cells[0, :2] = cells[0, 1::-1]
    with pytest.raises(ValueError, match="Nonpositive tetrahedron"):
        solve_tube(points, cells, faces, tags)


def test_solver_success_status_with_wrong_equilibrium_is_rejected(monkeypatch):
    monkeypatch.setattr("demos.solver.cad_tube.cg", lambda _matrix, rhs, **_kw: (rhs * 0, 0))
    result = solve_tube(*_annulus(8, 1, 1), relative_tolerance=2)
    assert result["cg_status"] == 0
    assert result["relative_error"] < result["relative_tolerance"]
    assert result["absolute_residual_n"] > result["absolute_residual_tolerance_n"]
    assert not result["accepted"]
