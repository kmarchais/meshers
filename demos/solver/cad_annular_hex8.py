# Copyright (c) 2026 Kevin Marchais

"""Measure plane-strain tube expansion using the exported Hex8 volume and quads."""

# ruff: file-ignore[private-member-access, import-private-name] - reuse the tube solver and VTK reader.
import argparse
import hashlib
import json
import sys
import tempfile
from itertools import pairwise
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
from demos.solver.cad_tube_frame import FRAME, OFFSET, ORIGIN
from tools.benchmark_hardware import hardware_snapshot

RELATIVE_TOLERANCE = 0.01
DISTANCE_MM = 0.1


SEAM_ATOL = 1e-8


def _check_seams(xyz: np.ndarray, quads: np.ndarray, tags: np.ndarray, ids: dict) -> dict:
    # Indexed OCC face order verified on both committed exchange files.
    np.testing.assert_equal(ids, {"outer": 1, "top": 2, "bottom": 3, "inner": 4})
    seam_nodes = {}
    for name, radius, angle in (("inner", tube.INNER, OFFSET), ("outer", tube.OUTER, 0.0)):
        wall = quads[tags == ids[name]]
        radial = radius * np.array([np.cos(angle), np.sin(angle)])
        on_seam = np.linalg.norm(xyz[:, :2] - radial, axis=1) < SEAM_ATOL
        nodes = np.unique(wall[on_seam[wall]])
        nodes = nodes[np.argsort(xyz[nodes, 2])]
        for node, cap in ((nodes[0], "bottom"), (nodes[-1], "top")):
            np.testing.assert_equal(np.count_nonzero(quads[tags == ids[cap]] == node), 2)
        edges = np.sort(np.stack((wall, np.roll(wall, 1, axis=1)), axis=-1), axis=-1)
        for pair in pairwise(nodes):
            np.testing.assert_equal(np.all(edges == sorted(pair), axis=-1).sum(), 2)
        seam_nodes[name] = len(nodes)
    return seam_nodes


def _generate(
    path: Path,
    size: float,
    route: str = "meshers",
    rotation: float = 0.0,
    counts: tuple[int, int, int] | None = None,
) -> tuple[meshers.HexMesh | meshers.Mesh, float]:
    if route == "gmsh":
        from demos.solver.cad_gmsh_annular_hex8 import generate  # ruff: ignore[import-outside-top-level] - optional backend.
    elif route != "meshers" or rotation:
        msg = "Unexpected route or rotation"
        raise ValueError(msg)
    else:
        from meshers._cad_hex_grid import annular_hex_counts  # ruff: ignore[import-outside-top-level] - optional CAD.
        from meshers._cad_profile import read_annulus  # ruff: ignore[import-outside-top-level] - optional CAD.

    start = perf_counter()
    if route == "gmsh":
        mesh = generate(path, size, rotation, counts)
    elif counts:
        mesh = annular_hex_counts(read_annulus(path), *counts, budget=2_000_000)
    else:
        mesh = meshers.generate_cad(path, method="annular-hex8", size=size)
    generation = perf_counter() - start
    if counts:
        np.testing.assert_array_equal(mesh.diagnostics["grid_cells"], counts)
    return mesh, generation


def _measure(  # ruff: ignore[too-many-locals] - timed assembly and independent load audit.
    path: Path,
    size: float,
    route: str = "meshers",
    rotation: float = 0.0,
    counts: tuple[int, int, int] | None = None,
) -> dict:
    mesh, generation = _generate(path, size, route, rotation, counts)
    start = perf_counter()
    with tempfile.TemporaryDirectory() as folder:
        volume, surface = (Path(folder) / f"{stem}.vtkhdf" for stem in ("volume", "surface"))
        mesh.write_vtkhdf(volume)
        mesh.write_vtkhdf(surface, surface=True)
        grid, xyz, cells, volumes = _read_grid(volume)
        _, surface_xyz, quads, tags = _read_grid(surface)
    readback_seconds = perf_counter() - start
    if counts:
        np.testing.assert_equal(len(cells), np.prod(counts))
    np.testing.assert_array_equal(xyz, surface_xyz)
    tilted = path.stem == "tilted-offset-tube"
    if tilted:
        xyz = (xyz - ORIGIN) @ FRAME
    topology = MeshHex(xyz.T, cells[:, INV_HEX_MAPPING[:8]].T)
    exterior = topology.boundary_facets()
    lookup = {
        tuple(sorted(face)): facet
        for facet, face in zip(exterior, topology.facets[:, exterior].T, strict=True)
    }
    facet_ids = np.array([lookup[tuple(sorted(face))] for face in quads])
    np.testing.assert_array_equal(np.sort(facet_ids), exterior)
    bore, caps, ids = tube._patches(xyz, quads, tags)
    seam_nodes = _check_seams(xyz, quads, tags, ids) if tilted else {}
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
    # The bilinear quad's vector area density is affine in (s,t). Each
    # shape function integrates to 1/4, with centroid at 1/3 or 2/3.
    a, b, c, d = xyz[bore].transpose(1, 0, 2)
    twist = a - b + c - d
    independent = np.zeros_like(xyz)
    for nodes, (s, t) in zip(bore.T, ((1, 1), (2, 1), (2, 2), (1, 2)), strict=True):
        area = np.cross(d - a + s / 3 * twist, b - a + t / 3 * twist)
        np.add.at(independent, nodes, tube.PRESSURE * area / 4)
    np.testing.assert_allclose(force, independent.ravel(), rtol=0, atol=1e-12)
    displacement, stats = tube._linear_solve(matrix, force, caps, tube._pins(xyz, caps), assembly)
    expansion = float(np.sum(independent * displacement) / tube.PRESSURE)
    np.testing.assert_allclose(force @ displacement.ravel(), tube.PRESSURE * expansion, rtol=1e-12)
    reference = tube._lame_bore_expansion()
    error = abs(expansion / reference - 1)
    wall = xyz[quads[tags == ids["outer"]], :2]
    chord = np.linalg.norm(wall - np.roll(wall, 1, axis=1), axis=2).max()
    sag = tube.OUTER - np.sqrt(tube.OUTER**2 - (chord / 2) ** 2)
    volume_error = abs(volumes.sum() / (np.pi * tube.HEIGHT * (tube.OUTER**2 - tube.INNER**2)) - 1)
    return dict(
        route=route,
        seam_nodes=seam_nodes,
        repair_seconds=0.0,
        rotation_rad=rotation,
        pressure_work_n_mm=float(force @ displacement.ravel()),
        **{
            k: mesh.diagnostics[k]
            for k in ("partition_setup_seconds", "partition_face_map")
            if k in mesh.diagnostics
        },
        fixture=path.name,
        fixture_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        size_mm=None if counts else size,
        grid_cells=mesh.diagnostics["grid_cells"],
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
    parser.add_argument("--counts", nargs=3, type=int, metavar=("RADIAL", "ANGULAR", "AXIAL"))
    args = parser.parse_args()
    sys.stdout.write(
        json.dumps(_measure(args.path, args.size, args.route, args.rotation, args.counts)) + "\n",
    )
