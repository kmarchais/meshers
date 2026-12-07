# Copyright (c) 2026 Kevin Marchais
"""Measure the manufactured axial load on exported curved annular tetrahedra."""

import argparse
import hashlib
import json
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np

# ruff: file-ignore[private-member-access, import-private-name] - share the archived solver and VTK reader.
from demos.solver import cad_tube as tube
from demos.solver import cad_tube_quadratic as quad
from demos.solver.cad_hex8 import _read_grid
from demos.solver.cad_tube_frame import FRAME, ORIGIN
from tools.benchmark_hardware import hardware_snapshot

WORK_TOLERANCE = 0.01


def _axial_load(
    xyz: np.ndarray,
    cells: np.ndarray,
    walls: np.ndarray,
    lam: float,
    mu: float,
) -> np.ndarray:
    """Return the nodal load from the body force and both curved wall tractions."""
    force = np.zeros_like(xyz)
    shape, deriv = quad._shape(quad._TET_BARY, quad.TET_EDGES)
    body = 2 * (lam + 2 * mu) / (tube.HEIGHT * tube.YOUNG)
    for batch in np.array_split(cells, (len(cells) + 255) // 256):
        jac = np.einsum("fni,qnr->fqir", xyz[batch], deriv)
        weights = np.linalg.det(jac) * quad._TET_WEIGHTS / 6
        np.add.at(force[:, 2], batch, body * (weights @ shape))

    # Degree-six traction integrand on the quadratic triangle.
    nodes, weights = np.polynomial.legendre.leggauss(5)
    a, b = np.meshgrid((nodes + 1) / 2, (nodes + 1) / 2)
    a, b = a.ravel(), b.ravel()
    weights = np.outer(weights, weights).ravel() * (1 - a) / 4
    shape, deriv = quad._shape(np.column_stack(((1 - a) * (1 - b), a, (1 - a) * b)), quad.TRI_EDGES)
    coords = xyz[walls]
    tangent = np.einsum("fni,qnr->fqri", coords, deriv)
    area = np.cross(tangent[:, :, 0], tangent[:, :, 1])
    strain = (1 - 2 * (shape @ coords)[:, :, 2] / tube.HEIGHT) / tube.YOUNG
    traction = area * strain[:, :, None] * [lam, lam, lam + 2 * mu]
    np.add.at(force, walls, np.einsum("q,qn,fqi->fni", weights, shape, traction))
    return force


def _measure(path: Path, route: str, size: float) -> dict:  # ruff: ignore[too-many-locals] - timed solver stages.
    start = perf_counter()
    if route == "meshers":
        mesh = meshers.generate_cad(path, method="annular", order=2, size=size)
    else:
        mesh = meshers.Mesh(*quad.gmsh_quadratic(path, size), (), {})
    generated = perf_counter()
    with tempfile.TemporaryDirectory() as folder:
        volume, surface = (Path(folder) / f"{stem}.vtkhdf" for stem in ("volume", "surface"))
        mesh.write_vtkhdf(volume)
        mesh.write_vtkhdf(surface, surface=True)
        _, xyz, cells, volumes = _read_grid(volume, quadratic=True)
        _, points, faces, tags = _read_grid(surface, quadratic=True)
    np.testing.assert_array_equal(xyz, mesh.points)
    np.testing.assert_array_equal(faces, mesh.surface)
    np.testing.assert_array_equal(xyz, points)
    np.testing.assert_array_equal(cells, mesh.tetrahedra)
    np.testing.assert_array_equal(tags, mesh.boundary_tags)
    read = perf_counter()
    if path.stem == "tilted-offset-tube":
        xyz = (xyz - ORIGIN) @ FRAME
    skin, labels = quad.quadratic_exterior(xyz, cells, faces, tags)
    _, caps, ids = tube._patches(xyz, skin, labels)
    walls = skin[np.isin(labels, [ids["inner"], ids["outer"]])]
    mu = tube.YOUNG / (2 * (1 + tube.POISSON))
    lam = 2 * mu * tube.POISSON / (1 - 2 * tube.POISSON)
    matrix, geo = quad._stiffness(xyz, cells)
    force = _axial_load(xyz, cells, walls, lam, mu)
    u, stats = tube._linear_solve(matrix, force.ravel(), caps, tube._pins(xyz, caps), read)
    work = float(np.sum(force * u))
    volume = np.pi * (tube.OUTER**2 - tube.INNER**2) * tube.HEIGHT
    reference = (lam + 2 * mu) * volume / (3 * tube.YOUNG**2)
    np.testing.assert_allclose(volumes.sum(), geo["signed_solid_volume_mm3"], rtol=1e-10)
    audit = quad._surface_audit(xyz, faces, tags)
    error = abs(work / reference - 1)
    volume_error = abs(volumes.sum() / volume - 1)
    return dict(
        generation_seconds=generated - start,
        readback_seconds=read - generated,
        **stats,
        **geo,
        geometry=audit,
        relative_volume_error=volume_error,
        work_n_mm=work,
        reference_work_n_mm=reference,
        relative_error=error,
        nodes=len(xyz),
        tet10=len(cells),
        boundary_tags=ids,
        peak_bytes=tube._peak_rss_bytes(),
        accepted=bool(
            error <= WORK_TOLERANCE
            and volume_error <= quad.RELATIVE_VOLUME_TOL
            and audit["all_faces_present"]
            and not audit["mislabelled_triangles"]
            and audit["two_sided_max_mm"] <= quad.DISTANCE_TOL_MM
            and stats["cg_status"] == 0
            and stats["absolute_residual_n"] <= tube.RESIDUAL_ATOL,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("route", choices=("meshers", "gmsh"))
    parser.add_argument("size", type=float)
    args = parser.parse_args()
    sys.stdout.write(
        json.dumps(
            dict(
                **_measure(args.fixture, args.route, args.size),
                hardware=hardware_snapshot(),
                fixture_sha256=hashlib.sha256(args.fixture.read_bytes()).hexdigest(),
            ),
        ),
    )
