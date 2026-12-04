# Copyright (c) 2026 Kevin Marchais
"""Measure affine Tet10 cost at a shared sampled 0.015 mm notch tolerance."""

from __future__ import annotations

import argparse
import json
import multiprocessing
import os
from functools import partial
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np
from cad_cubic import TARGET, evaluate
from cad_notch_gmsh import configuration
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.TopAbs import TopAbs_FACE
from OCP.TopoDS import TopoDS
from pueue_progress import Job

from benchmarks.cad.metrics import _reverse_distance  # ruff: ignore[import-private-name] - Use the benchmark CAD-to-skin distance metric.
from tools.cad_benchmark import _digest  # ruff: ignore[import-private-name] - Match the benchmark fixture and script digests.
from tools.cad_reference.exchange import _read_shape, index_shapes  # ruff: ignore[import-private-name] - Use the solver's quadratic basis and node ordering.

if TYPE_CHECKING:
    from types import ModuleType

LIMIT = 0.015


def cylinder_check(  # ruff: ignore[too-many-locals] - Track both distances and the worst barycentric sample at each level.
    path: Path,
    xyz: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    geometry: dict,
) -> None:
    """Record sampled two-sided distances on the trimmed cylindrical face."""
    cylinders = []
    for tag, face in enumerate(index_shapes(_read_shape(path), TopAbs_FACE), 1):
        surface = BRepAdaptor_Surface(TopoDS.Face_s(face))
        if surface.GetType() == GeomAbs_Cylinder:
            cylinders.append((tag, surface))
    ((tag, surface),) = cylinders
    tri = faces[tags == tag].astype(np.int64)
    cyl = surface.Cylinder()
    origin = np.array(cyl.Location().Coord())
    frame = np.array([axis.Direction().Coord() for axis in (cyl.XAxis(), cyl.YAxis(), cyl.Axis())])
    local = (xyz[tri] - origin) @ frame.T
    u0, u1 = surface.FirstUParameter(), surface.LastUParameter()
    v0, v1 = surface.FirstVParameter(), surface.LastVParameter()
    radius = cyl.Radius()
    levels = []
    for n in (8, 16, 32):
        weights = np.array([(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]) / n
        points = weights @ local
        angle = np.arctan2(points[:, :, 1], points[:, :, 0])
        mid = (u0 + u1) / 2
        angle = np.clip(mid + (angle - mid + np.pi) % (2 * np.pi) - np.pi, u0, u1)
        nearest = np.stack(
            (radius * np.cos(angle), radius * np.sin(angle), np.clip(points[:, :, 2], v0, v1)),
            axis=-1,
        )
        dist = np.linalg.norm(points - nearest, axis=2)
        t, w = np.unravel_index(dist.argmax(), dist.shape)
        u, v = np.meshgrid(np.linspace(u0, u1, 4 * n + 1), np.linspace(v0, v1, n + 1))
        probes = np.stack((radius * np.cos(u), radius * np.sin(u), v), axis=-1).reshape(-1, 3)
        reverse = _reverse_distance(xyz, tri, probes @ frame + origin)
        levels.append(
            {
                "n": n,
                "mesh_to_cad_mm": float(dist[t, w]),
                "cad_to_mesh_mm": reverse,
                "worst_triangle_xyz_mm": xyz[tri[t]].tolist(),
                "barycentric": weights[w].tolist(),
                "worst_axial_fraction": float((points[t, w, 2] - v0) / (v1 - v0)),
            },
        )
    geometry["trimmed_cylinder_samples"] = levels
    if (
        max(
            geometry["sampled_two_sided_max_mm"],
            *(max(level["mesh_to_cad_mm"], level["cad_to_mesh_mm"]) for level in levels),
        )
        > LIMIT
    ):
        geometry["status"] = "missed_matched_geometry"


def size_face(size: float, gmsh: ModuleType) -> None:
    """Limit Gmsh sizing on the cylinder and its bounding entities."""
    model = gmsh.model
    (cylinder,) = [tag for _, tag in model.getEntities(2) if model.getType(2, tag) == "Cylinder"]
    entities = {(2, cylinder), *model.getBoundary([(2, cylinder)], oriented=False)}
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0)
    model.mesh.setSizeCallback(
        lambda dim, tag, _x, _y, _z, lc: min(lc, size) if (dim, tag) in entities else lc,
    )


def worker(case: str, route: str, sag: float | None, size: float | None) -> dict:
    """Measure one affine Tet10 mesh at the requested curvature and face sizes.

    Returns:
        Geometry, solve and cost measurements for the fixture.
    """
    with Path(os.devnull).open("w", encoding="utf-8") as quiet:
        os.dup2(quiet.fileno(), 1)
    return evaluate(
        case,
        route,
        0,
        0,
        frame_study=True,
        size_mm=4,
        chord_tolerance=sag,
        gmsh_prepare=partial(size_face, size) if size else None,
        geometry_check=cylinder_check,
    )


def main() -> None:
    """Write affine Tet10 measurements at matched notch geometry tolerance."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    config = configuration()
    config["script_sha256"]["demos/solver/cad_notch_fidelity.py"] = _digest(Path(__file__))
    result = {
        "configuration": config,
        "bulk_size_mm": 4,
        "geometry_limit_mm": LIMIT,
        "relative_energy_limit": TARGET,
        "runs": [],
    }
    settings = [
        ("prism10", None, None),
        ("gmsh10", 0.01, None),
        ("gmsh10", 0.01, 0.5),
        ("gmsh10", 0.005, 0.3),
    ]
    passed = set()
    jobs = [
        (case, *setting, r)
        for r in range(1, 4)
        for case in ("notch.step", "notch.iges", "rotated-notch.step", "rotated-notch.iges")
        for setting in settings
    ]
    with Job(parts=[str(j) for j in jobs]) as job:
        for case, route, sag, size, repeat in jobs:
            key = case, route, sag, size
            label = str((*key, repeat))
            with job.part(label) as part:
                if repeat > 1 and key not in passed:
                    continue
                part.update(0, "Generate, sample, and solve", repeat=repeat, force=True)
                start = perf_counter()
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row = pool.apply_async(worker, key).get(180)
                except Exception as exc:  # ruff: ignore[blind-except] - Archive every worker failure and continue the remaining cases.
                    row = {"status": "failed", "reason": repr(exc)}
                if row["status"] == "accepted":
                    passed.add(key)
                result["runs"].append(
                    dict(
                        case=case,
                        route=route,
                        rim_sag_mm=sag,
                        face_size_mm=size,
                        repeat=repeat,
                        worker_wall_seconds=perf_counter() - start,
                        **row,
                    ),
                )
                output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
