# Copyright (c) 2026 Kevin Marchais

"""Measure plane-strain tube expansion using the exported Hex8 volume and quads."""

# ruff: file-ignore[private-member-access, import-private-name] - reuse the tube solver and VTK reader.
import argparse
import hashlib
import json
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np
from skfem import Basis, ElementHex1, ElementVector, FacetBasis, LinearForm, MeshHex, asm
from skfem.helpers import dot
from skfem.io.meshio import INV_HEX_MAPPING
from skfem.models.elasticity import linear_elasticity

from demos.solver import cad_tube as tube
from demos.solver.cad_hex8 import _read_grid, _shape_percentiles
from tools.benchmark_hardware import hardware_snapshot

RELATIVE_TOLERANCE = 0.01
DISTANCE_MM = 0.1


def _measure(path: Path, size: float, route: str = "meshers", rotation: float = 0.0) -> dict:  # ruff: ignore[too-many-locals] - timed assembly and independent load audit.
    if route == "gmsh":
        from demos.solver.cad_gmsh_annular_hex8 import generate  # ruff: ignore[import-outside-top-level] - optional backend.
    elif route != "meshers" or rotation:
        msg = "Unexpected route or rotation"
        raise ValueError(msg)
    start = perf_counter()
    mesh = (
        generate(path, size, rotation)
        if route == "gmsh"
        else meshers.generate_cad(path, method="annular-hex8", size=size)
    )
    generation = perf_counter() - start
    with tempfile.TemporaryDirectory() as folder:
        volume, surface = (Path(folder) / f"{stem}.vtkhdf" for stem in ("volume", "surface"))
        mesh.write_vtkhdf(volume)
        mesh.write_vtkhdf(surface, surface=True)
        grid, xyz, cells, volumes = _read_grid(volume)
        _, surface_xyz, quads, tags = _read_grid(surface)
    readback_seconds = perf_counter() - start - generation
    np.testing.assert_array_equal(xyz, surface_xyz)
    topology = MeshHex(xyz.T, cells[:, INV_HEX_MAPPING[:8]].T)
    exterior = topology.boundary_facets()
    lookup = {
        tuple(sorted(face)): facet
        for facet, face in zip(exterior, topology.facets[:, exterior].T, strict=True)
    }
    facet_ids = np.array([lookup[tuple(sorted(face))] for face in quads])
    np.testing.assert_array_equal(np.sort(facet_ids), exterior)
    bore, caps, ids = tube._patches(xyz, quads, tags)
    assembly = perf_counter()
    element = ElementVector(ElementHex1())
    basis = Basis(topology, element, intorder=3)
    mu = tube.YOUNG / (2 * (1 + tube.POISSON))
    matrix = asm(linear_elasticity(2 * mu * tube.POISSON / (1 - 2 * tube.POISSON), mu), basis)
    water = FacetBasis(topology, element, facets=facet_ids[tags == ids["inner"]], intorder=3)

    @LinearForm
    def pressure(v: np.ndarray, w: dict) -> np.ndarray:
        return -tube.PRESSURE * dot(w.n, v)

    force = asm(pressure, water)
    # Each bore quad is a planar rectangle. Its oriented area vector and mean
    # nodal displacement integrate the Q1 flux exactly.
    p = xyz[bore]
    area = np.cross(p[:, 3] - p[:, 0], p[:, 1] - p[:, 0])
    independent = np.zeros_like(xyz)
    np.add.at(independent, bore, tube.PRESSURE * area[:, None] / 4)
    np.testing.assert_allclose(force, independent.ravel(), rtol=0, atol=1e-12)
    displacement, stats = tube._linear_solve(matrix, force, caps, tube._pins(xyz, caps), assembly)
    expansion = float(np.sum(area * displacement[bore].mean(axis=1)))
    np.testing.assert_allclose(force @ displacement.ravel(), tube.PRESSURE * expansion, rtol=1e-12)
    reference = tube._lame_bore_expansion()
    error = abs(expansion / reference - 1)
    sectors = mesh.diagnostics["grid_cells"][1]
    sag = tube.OUTER * (1 - np.cos(np.pi / sectors))
    volume_error = abs(volumes.sum() / (np.pi * tube.HEIGHT * (tube.OUTER**2 - tube.INNER**2)) - 1)
    return dict(
        route=route,
        rotation_rad=rotation,
        pressure_work_n_mm=float(force @ displacement.ravel()),
        **{
            k: mesh.diagnostics[k]
            for k in ("partition_setup_seconds", "partition_face_map")
            if k in mesh.diagnostics
        },
        fixture=path.name,
        fixture_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        size_mm=size,
        hex8=len(cells),
        nodes=len(xyz),
        boundary_tags=ids,
        generation_seconds=generation,
        **stats,
        readback_seconds=readback_seconds,
        peak_bytes=tube._peak_rss_bytes(),
        minimum_jacobian_bound=mesh.diagnostics["minimum_jacobian_bound"],
        scaled_jacobian_percentiles=_shape_percentiles(grid),
        exact_wall_sag_mm=sag,
        relative_volume_error=volume_error,
        expansion_mm3=expansion,
        reference_mm3=reference,
        relative_error=error,
        accepted=bool(
            error <= RELATIVE_TOLERANCE
            and volume_error <= RELATIVE_TOLERANCE
            and sag <= DISTANCE_MM
            and stats["cg_status"] == 0
            and stats["absolute_residual_n"] <= tube.RESIDUAL_ATOL,
        ),
        hardware=hardware_snapshot(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("size", type=float)
    parser.add_argument("route", nargs="?", choices=("meshers", "gmsh"), default="meshers")
    parser.add_argument("rotation", nargs="?", type=float, default=0.0)
    args = parser.parse_args()
    sys.stdout.write(json.dumps(_measure(args.path, args.size, args.route, args.rotation)) + "\n")
