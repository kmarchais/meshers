# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Profile CAD generation at fixed spacing and measure the returned Tet10 in Gmsh."""

import argparse
import hashlib
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import gmsh
import meshers
import numpy as np
from pueue_progress import Job

from benchmarks.cad.metrics import _reverse_distance  # ruff: ignore[import-private-name] - shared CAD metric.
from demos.solver.cad_tube_quadratic import TRI_EDGES, _shape, quadratic_exterior  # ruff: ignore[import-private-name] - shared Tri6 basis.

FIXTURES = Path(__file__).parent / "fixtures"
SIZE = 0.4
VOLUME = {"notch": 384 - 4.5 * np.pi, "plate": 384 - 9 * np.pi, "tube": 64 * np.pi}


def _metrics(solid: str) -> dict:
    ids, _ = gmsh.model.mesh.getElementsByType(11)
    local, weights = gmsh.model.mesh.getIntegrationPoints(11, "Gauss3")
    _, det, _ = gmsh.model.mesh.getJacobians(11, local)
    volume = float((det.reshape(-1, len(weights)) @ weights).sum())
    return {
        "cells": len(ids),
        "nodes": len(gmsh.model.mesh.getNodes()[0]),
        "minimum_det": float(gmsh.model.mesh.getElementQualities(ids, "minDetJac").min()),
        "volume_mm3": volume,
        "relative_volume_error": abs(volume / VOLUME[solid] - 1),
    }


def _add_tet10(mesh: meshers.Mesh) -> None:
    entity = gmsh.model.addDiscreteEntity(3)
    gmsh.model.mesh.addNodes(3, entity, np.arange(1, len(mesh.points) + 1), mesh.points.ravel())
    gmsh_order = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
    gmsh.model.mesh.addElementsByType(entity, 11, [], (mesh.tetrahedra[:, gmsh_order] + 1).ravel())


def validate_tet10(mesh: meshers.Mesh, solid: str, *, single_thread: bool) -> dict[str, float]:
    """Return Gmsh geometry measurements after checking the quadratic boundary."""
    quadratic_exterior(mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        if single_thread:
            gmsh.option.setNumber("General.NumThreads", 1)
        _add_tet10(mesh)
        return _metrics(solid)
    finally:
        gmsh.finalize()


def _native(path: Path) -> tuple[dict, meshers.Mesh]:
    method = "annular" if path.stem == "tube" else "prism"
    times = []
    for _ in range(8):
        mesh = meshers.generate_cad(path, method=method, size=SIZE, order=2)
        times.append(mesh.diagnostics["native_mesh_seconds"])
    gmsh.clear()
    _add_tet10(mesh)
    quadratic_exterior(mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    arrays = ("points", "tetrahedra", "surface", "boundary_tags")
    return {
        **_metrics(path.stem),
        "native_median_s": median(times[1:]),
        "native_times_s": times,
        "meshers_volume_mm3": mesh.diagnostics["volume"],
        "minimum_jacobian_ratio": mesh.diagnostics["minimum_jacobian_ratio"],
        "arrays_sha256": {
            k: hashlib.sha256(getattr(mesh, k).tobytes()).hexdigest() for k in arrays
        },
    }, mesh


def _reference(path: Path) -> dict:
    gmsh.clear()
    gmsh.model.occ.importShapes(str(path))
    gmsh.model.occ.synchronize()
    start = perf_counter()
    gmsh.model.mesh.generate(3)
    linear = perf_counter()
    gmsh.model.mesh.setOrder(2)
    elevated = perf_counter()
    return {**_metrics(path.stem), "linear_s": linear - start, "elevation_s": elevated - linear}


def _sample_skin(points: np.ndarray, faces: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # Split each Tri6 into sixteen planar triangles evaluated on its curved mapping.
    subdivisions = 4
    uv = [(i, j) for i in range(subdivisions + 1) for j in range(subdivisions + 1 - i)]
    triangles = []
    for i, j in uv:
        if i + j < subdivisions:
            triangles.append([uv.index(q) for q in ((i, j), (i + 1, j), (i, j + 1))])
        if i + j < subdivisions - 1:
            triangles.append([uv.index(q) for q in ((i + 1, j), (i + 1, j + 1), (i, j + 1))])
    bary = np.array([(subdivisions - i - j, i, j) for i, j in uv]) / subdivisions
    basis, _ = _shape(bary, TRI_EDGES)
    xyz = (basis @ points[faces]).reshape(-1, 3)
    connectivity = np.arange(len(faces))[:, None, None] * len(uv) + triangles
    return xyz, connectivity.reshape(-1, 3)


def _skin_distances(mesh: meshers.Mesh) -> dict:
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    _, faces = gmsh.model.mesh.getElementsByType(9)
    order = np.argsort(tags)
    reference = _sample_skin(
        xyz.reshape(-1, 3)[order],
        np.searchsorted(tags[order], faces).reshape(-1, 6),
    )
    native = _sample_skin(mesh.points, mesh.surface)
    return {
        "native_to_gmsh_mm": _reverse_distance(*reference, native[0]),
        "gmsh_to_native_mm": _reverse_distance(*native, reference[0]),
    }


def main() -> None:
    """Compare native and Gmsh Tet10 output for the six exchange fixtures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("General.NumThreads", 1)
    for name in ("Mesh.MeshSizeMin", "Mesh.MeshSizeMax"):
        gmsh.option.setNumber(name, SIZE)
    paths = [FIXTURES / f"{s}.{f}" for s in VOLUME for f in ("step", "iges")]
    rows = {}
    with Job(parts=[p.name for p in paths]) as job:
        for path in paths:
            with job.part(path.name) as part:
                part.update(0, "Generate native curved mesh", size_mm=SIZE, force=True)
                row, mesh = _native(path)
                part.update(0.6, "Generate Gmsh reference", cells=row["cells"], force=True)
                rows[path.name] = {"meshers": row, "gmsh": _reference(path)}
                rows[path.name]["sampled_skin_distance"] = _skin_distances(mesh)
                args.output.write_text(json.dumps(rows, indent=2) + "\n")
                job.result(path.name, cells=row["cells"], volume_mm3=row["volume_mm3"])
    gmsh.finalize()


if __name__ == "__main__":
    main()
