# Copyright (c) 2026 Kevin Marchais

"""Exercise the tagged quadratic CAD mesh through the pressure solver."""

import numpy as np
import pytest

pytest.importorskip("OCP")
pytest.importorskip("scipy")
from meshers import generate_cad

from demos.solver.cad_tube_quadratic import solve_tube
from tools.cad_benchmark import FIXTURES


@pytest.mark.parametrize("extension", ["step", "iges"])
def test_quadratic_annular_pressure(extension):
    mesh = generate_cad(FIXTURES / f"tube.{extension}", method="annular", order=2, size=2)
    result = solve_tube(mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    assert result["accepted"]
    assert result["signed_solid_volume_mm3"] == pytest.approx(mesh.diagnostics["volume"])
    assert result["signed_solid_volume_mm3"] == pytest.approx(64 * np.pi, rel=0.0001)
    assert mesh.diagnostics["minimum_jacobian_ratio"] > 0
    assert result["reference_bore_volume_change_mm3"] == pytest.approx(531 * np.pi / 3200)
    broken = mesh.surface.copy()
    broken[0, [3, 4]] = broken[0, [4, 3]]
    with pytest.raises(ValueError, match="Tri6 midside"):
        solve_tube(mesh.points, mesh.tetrahedra, broken, mesh.boundary_tags)


def test_affine_certificate_rejects_rounded_midpoint():
    from demos.solver.cad_tube_quadratic import TET_EDGES, _affine_cells

    corners = np.array([[1., 0, 0], [2., 0, 0], [1., 1, 0], [1., 0, 1]])
    edges = corners[TET_EDGES].mean(axis=1)
    exact = np.vstack((corners, edges))
    rounded = exact.copy()
    rounded[0, 0] = np.nextafter(1., 2.)
    # The usual floating-point midpoint comparison still passes on this edge.
    assert rounded[:2, 0].mean() == rounded[4, 0]
    np.testing.assert_array_equal(_affine_cells(np.stack((exact, rounded))), [True, False])
