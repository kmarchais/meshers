# Copyright (c) 2026 Kevin Marchais

"""Measure Tet4 pressure and facet error on the close-seam sleeve fixtures."""

from __future__ import annotations

import hashlib
import json
import math
import os
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import TYPE_CHECKING
from unittest.mock import patch

import cad_sleeve_face_audit as audit
import cad_sleeve_transfer as transfer
import cad_tube as tube
import gmsh
import meshers
import numpy as np
import pyvista as pv
from cad_sleeve_pressure import MAX_COMPLIANCE_ERROR
from cad_tube import _exterior, _peak_rss_bytes, _stiffness  # ruff: ignore[import-private-name] - reuse the reference Tet4 elasticity and surface checks.
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job
from test_cad_revolution import _offset_bore, _write  # ruff: ignore[import-private-name] - use the regression fixture and its STEP writer.

from benchmarks.cad.metrics import EDGES, _percentiles, _topology  # ruff: ignore[import-private-name] - use the published quality and topology measurements.
from tools.cad_benchmark import _configuration, _digest, _gmsh_arrays  # ruff: ignore[import-private-name] - reuse the archived benchmark configuration and fixture hashes.

if TYPE_CHECKING:
    from collections.abc import Callable

NEAR_COINCIDENT_ANGLE = 1.21e-9
STEPPED_BORE_TAG = 7

CORPUS = audit.CORPUS


def fixture(
    folder: Path,
    ext: str,
    angle: float | None,
    inner: float,
    scale: float,
) -> tuple[Path, np.ndarray, Callable[[np.ndarray], np.ndarray]]:
    """Return the exchange file, meridian profile and world-to-local transform."""
    if angle is None:
        transform = gp_Trsf()
        transform.SetRotation(gp_Ax1(gp_Pnt(3, -1, 2), gp_Dir(1, 2, -3)), 0.81)
        inverse = transform.Inverted()
        return (
            CORPUS / f"oblique-transfer.{ext}",
            transfer.PROFILE,
            lambda x: np.array([gp_Pnt(*p).Transformed(inverse).Coord() for p in x]),
        )
    _, frames = _offset_bore(0, angle)
    outer, bore = [
        audit.primitives.BRepPrimAPI_MakeCylinder(frame, r * scale, 3 * scale).Shape()
        for frame, r in zip(frames, (4, inner), strict=True)
    ]
    path = folder / f"tube.{ext}"
    _write(audit.ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(outer, bore).Shape(), path)
    frame = frames[0]
    axes = np.array([
        v.Coord() for v in (frame.XDirection(), frame.YDirection(), frame.Direction())
    ])
    profile = scale * np.array([(inner, 0), (4, 0), (4, 3), (inner, 3)])
    return path, profile, lambda x: (x - frame.Location().Coord()) @ axes.T


def geometry(
    x: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    profile: np.ndarray,
) -> list[list[float]]:
    """Return sampled distances from the facets to the CAD and back."""
    distances = []
    mapping = []
    for a, b in zip(profile, np.roll(profile, -1, axis=0), strict=True):
        tag = min(
            np.unique(tags),
            key=lambda k: audit.segment_distance(x[faces[tags == k]], a, b).max(),
        )
        mapping.append(int(tag))
        tri = faces[tags == tag]
        forward = audit.segment_distance(audit.lattice(4) @ x[tri], a, b).max()
        rz = a + np.linspace(0, 1, 17)[:, None] * (b - a)
        theta = np.arange(256) * math.tau / 256
        cad = np.stack(
            np.broadcast_arrays(rz[:, :1] * np.cos(theta), rz[:, :1] * np.sin(theta), rz[:, 1:]),
            axis=-1,
        ).reshape(-1, 3)
        surf = pv.PolyData.from_regular_faces(x, tri)
        _, closest = surf.find_closest_cell(cad, return_closest_point=True)
        distances.append([forward, np.linalg.norm(closest - cad, axis=1).max()])
    np.testing.assert_array_equal(
        mapping,
        list(range(1, 8)) if len(profile) == len(transfer.PROFILE) else [3, 1, 2, 4],
    )
    return distances


def _bore_load(x: np.ndarray, faces: np.ndarray, tags: np.ndarray) -> np.ndarray:
    bore = faces[tags == STEPPED_BORE_TAG]
    a, b, c = x[bore].transpose(1, 0, 2)
    area = np.cross(c - a, b - a) / 2
    np.testing.assert_array_less(0, (area[:, :2] * x[bore].mean(axis=1)[:, :2]).sum(axis=1))
    rhs = np.zeros_like(x)
    np.add.at(rhs, bore, area[:, None] / 3)
    return rhs


def clamp(
    x: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
) -> dict[str, object]:
    """Return pressure errors and timings for the linear mesh with a fixed base."""
    start = perf_counter()
    with patch.multiple(tube, YOUNG=2.5, POISSON=0.25):
        matrix, _ = _stiffness(x, cells)
    rhs = _bore_load(x, faces, tags)
    free = np.ones_like(x, dtype=bool)
    free[faces[tags == 1]] = False
    k = matrix[free.ravel()][:, free.ravel()]
    f = rhs[free]
    assembled = perf_counter()
    u = transfer.rcm(k, f)
    solved = perf_counter()
    ref = json.loads((CORPUS / "2026-12-01-sleeve-transfer.json").read_text())["reference"]
    target, allowance = ref["compliance"][-1], ref["allowance"]
    return {
        "relative_error": (abs(f @ u - target) + allowance) / (target - allowance),
        "residual": np.linalg.norm(k @ u - f) / np.linalg.norm(f),
        "free_dofs": len(u),
        "assembly_seconds": assembled - start,
        "solve_seconds": solved - assembled,
    }


def read_grid(
    folder: Path,
    mesh: meshers.Mesh,
    *,
    surface: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Return VTKHDF coordinates, connectivity and optional surface labels."""
    name = "surface" if surface else "volume"
    out = folder / f"{name}.vtkhdf"
    mesh.write_vtkhdf(out, surface=surface)
    grid = pv.read(out)
    np.testing.assert_array_equal(grid.celltypes, 5 if surface else 10)
    conn = grid.cell_connectivity.reshape(-1, 3 if surface else 4)
    np.testing.assert_array_equal(grid.points, mesh.points)
    np.testing.assert_array_equal(conn, mesh.surface if surface else mesh.tetrahedra)
    tags = grid.cell_data["BoundaryTag"] if surface else None
    if surface:
        np.testing.assert_array_equal(tags, mesh.boundary_tags)
    return grid.points.copy(), conn.copy(), tags


def _check_budget(path: Path, size: float, cells: np.ndarray) -> None:
    opts = {"order": 1, "method": "revolution", "size": size}
    limited = meshers.generate_cad(path, **opts, max_tetrahedra=len(cells))
    np.testing.assert_array_equal(limited.tetrahedra, cells)
    try:
        meshers.generate_cad(path, **opts, max_tetrahedra=len(cells) - 1)
    except (RuntimeError, ValueError) as exc:
        if "budget" not in str(exc) and "max_tetrahedra" not in str(exc):
            raise
    else:
        msg = "Exceeded cell budget"
        raise AssertionError(msg)


def _score_pressure(
    row: dict,
    x: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
) -> None:
    scale = row["scale"]
    if row["angle"] is None:
        row.update(clamp(x, cells, faces, tags))
        limit = 1e-8
    else:
        with patch.multiple(
            tube,
            INNER=row["inner"] * scale,
            OUTER=4 * scale,
            HEIGHT=3 * scale,
            CG_ATOL=tube.CG_ATOL * scale**2,
            RESIDUAL_ATOL=1e-8 * scale**2,
        ):
            result = tube.solve_tube(x, cells, faces, tags)
        row.update({
            k: result[k]
            for k in (
                "free_dofs",
                "assembly_seconds",
                "solve_seconds",
                "relative_error",
                "cg_status",
            )
        })
        row["residual"] = result["absolute_residual_n"]
        limit = 1e-8 * scale**2
    row.update(residual_limit=limit, peak_rss_bytes=_peak_rss_bytes())
    row["accepted"] = bool(
        row["residual"] <= limit
        and row.get("cg_status", 0) == 0
        and row["relative_error"] <= MAX_COMPLIANCE_ERROR
        and np.max(row["face_distances_mm"]) <= 0.025 * scale,
    )


def _record_geometry(
    row: dict,
    x: np.ndarray,
    vol: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
) -> None:
    scale = row["scale"]
    stepped = row["angle"] is None
    inner, height = (2.5, 6) if stepped else (row["inner"] * scale, 3 * scale)
    target_volume = transfer.VOLUME if stepped else math.pi * ((4 * scale) ** 2 - inner**2) * height
    row["relative_volume_error"] = abs(vol.sum() / target_volume - 1)
    a, b, c = x[faces[tags == (7 if stepped else 4)]].transpose(1, 0, 2)
    bore_area = np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2
    row["relative_bore_area_error"] = abs(bore_area / (math.tau * inner * height) - 1)


def trial(  # ruff: ignore[too-many-locals] - check native diagnostics against independently read volume and surface arrays.
    folder: Path,
    path: Path,
    profile: np.ndarray,
    local: Callable[[np.ndarray], np.ndarray],
    row: dict[str, object],
) -> None:
    """Record the linear mesh and pressure measurements for one fixture."""
    route, size, scale = row["route"], row["size_mm"], row["scale"]
    start = perf_counter()
    if route.startswith("gmsh"):
        prepare = None
        if route == "gmsh-sewn":
            prepare = partial(audit.sleeve.sew_sleeve, report=row.setdefault("repair", {}))
        arrays = _gmsh_arrays(gmsh, path, size, "gmsh-delaunay", prepare=prepare)
        mesh = meshers.Mesh(*arrays, tuple(np.empty((0, 2), int) for _ in range(3)), {})
    else:
        mesh = meshers.generate_cad(path, method="revolution", order=1, size=size)
        row["diagnostics"] = mesh.diagnostics
    row["generation_seconds"] = perf_counter() - start
    world, cells, _ = read_grid(folder, mesh, surface=False)
    _, skin, original_tags = read_grid(folder, mesh, surface=True)
    faces, tags = _exterior(cells, skin, original_tags)
    digest = hashlib.sha256()
    for array in (cells, world, skin, original_tags):
        digest.update(array.tobytes())
    x = local(world)
    vol = np.linalg.det(x[cells[:, 1:]] - x[cells[:, :1]]) / 6
    np.testing.assert_array_less(0, vol.min())
    row.update(
        cells=len(cells),
        nodes=len(x),
        mesh_sha256=digest.hexdigest(),
        volume_mm3=vol.sum(),
        min_cell_volume_mm3=vol.min(),
    )
    squared_edges = sum(
        np.sum((world[cells[:, a]] - world[cells[:, b]]) ** 2, axis=1) for a, b in EDGES
    )
    signed = np.linalg.det(world[cells[:, 1:]] - world[cells[:, :1]]) / 6
    quality = 72 * np.sqrt(3) * signed / squared_edges**1.5
    _record_geometry(row, x, vol, faces, tags)
    row["mmg_quality"] = _percentiles(quality)
    row["topology"] = _topology(cells, skin, signed)
    topology = row["topology"]
    np.testing.assert_equal(len(topology["component_signed_volumes_mm3"]), 1)
    np.testing.assert_equal(topology["surface_matches_tetrahedral_boundary"], desired=True)
    np.testing.assert_equal(topology["inconsistent_interior_orientations"], 0)
    np.testing.assert_equal(topology["nonmanifold_tet_faces"], 0)
    np.testing.assert_equal(topology["boundary_edges_with_incidence_other_than_two"], 0)
    if route == "public":
        np.testing.assert_equal(topology["boundary_winding_mismatches"], 0)
        np.testing.assert_allclose(quality.min(), mesh.diagnostics["minimum_mmg_quality"])
        np.testing.assert_equal(np.isclose(vol.sum(), mesh.diagnostics["volume"]), desired=True)
        _check_budget(path, size, cells)
        edges = faces[:, audit.quad.TRI_EDGES]
        mids = world[edges].mean(axis=2).reshape(-1, 3)
        virtual = np.arange(len(mids)).reshape(-1, 3) + len(world)
        row["trim_bounds_mm"] = audit.seam_bounds(
            path,
            np.vstack((world, mids)),
            np.column_stack((faces, virtual)),
            tags,
            1e-7 * scale,
        )
    row["face_distances_mm"] = geometry(x, faces, tags, profile)
    _score_pressure(row, x, cells, faces, tags)


def _attempt(
    folder: Path,
    path: Path,
    profile: np.ndarray,
    local: Callable[[np.ndarray], np.ndarray],
    row: dict,
) -> None:
    try:
        with (
            patch.object(audit.cad_reader, "close_seam_phases", return_value=None)
            if row["route"] == "baseline"
            else nullcontext()
        ):
            trial(folder, path, profile, local, row)
    except Exception as exc:  # ruff: ignore[blind-except] - archive third-party failures per trial.
        row["failure"] = f"{type(exc).__name__}: {exc}"


def main() -> None:
    """Run each Tet4 case until it passes or exhausts the spacing schedule."""
    cases = [(ext, None, 2, 1) for ext in ("step", "iges")] + [
        ("step", a, r, s)
        for a, r, s in [
            (NEAR_COINCIDENT_ANGLE, 2, 1),
            (math.tau - 1e-7, 2, 1),
            (0.717, 2, 1),
            (NEAR_COINCIDENT_ANGLE, 3.8, 1),
            (NEAR_COINCIDENT_ANGLE, 2, 0.5),
            (NEAR_COINCIDENT_ANGLE, 2, 2),
        ]
    ]
    report = {"configuration": _configuration(), "runs": []}
    config = report["configuration"]
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config["script_sha256"][str(Path(__file__).relative_to(Path.cwd()))] = _digest(Path(__file__))
    report["configuration"].pop("gmsh_sweep")
    report["configuration"]["gmsh_algorithm_3d"] = 1
    output = CORPUS / "2026-12-01-sleeve-tet4.json"
    with TemporaryDirectory() as tmp, Job(parts=["cases"]) as job, job.part("cases") as part:
        folder = Path(tmp)
        for i, (ext, angle, inner, scale) in enumerate(cases):
            path, profile, local = fixture(folder, ext, angle, inner, scale)
            coarse = 0.9375 if angle is None else 0.75 * scale
            routes = ["baseline", "public", "gmsh"]
            if ext == "iges":
                routes.append("gmsh-sewn")
            for route in routes:
                compare = angle is None or ((angle, inner, scale) == (NEAR_COINCIDENT_ANGLE, 2, 1))
                factors = [1, 0.65, 0.4, 0.28, 0.21] if compare and route != "baseline" else [1]
                if angle is None and route.startswith("gmsh"):
                    factors.append(0.18)
                for factor in factors:
                    part.update(
                        i / len(cases),
                        f"{route} {ext} at {coarse * factor:g} mm",
                        case=i + 1,
                        force=True,
                    )
                    row = {
                        "ext": ext,
                        "angle": angle,
                        "inner": inner,
                        "scale": scale,
                        "route": route,
                        "size_mm": coarse * factor,
                        "input_sha256": _digest(path),
                    }
                    _attempt(folder, path, profile, local, row)
                    report["runs"].append(row)
                    output.write_text(json.dumps(report, indent=2) + "\n")
                    if row.get("accepted") or "failure" in row:
                        break


if __name__ == "__main__":
    main()
