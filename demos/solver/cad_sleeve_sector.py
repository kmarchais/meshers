# Copyright (c) 2026 Kevin Marchais

"""Replay the nearest-sector sleeve experiment with the frozen pressure solvers."""

from __future__ import annotations

import json
import math
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

import cad_sleeve_phase as phase
import meshers
import numpy as np
from cad_sleeve_phase import prototype
from cad_sleeve_pressure import MAX_COMPLIANCE_ERROR, MAX_RELATIVE_RESIDUAL
from cad_sleeve_transfer import case
from cad_tube_quadratic import gmsh_quadratic, solve_tube
from OCP.gp import gp_Ax2, gp_Pnt
from pueue_progress import Job
from test_cad_revolution import _offset_bore, _write, ocp, primitives  # ruff: ignore[import-private-name] - use the regression fixture and its STEP writer.

from demos.solver import cad_tube as tube
from tools.performance_worker import cell_geometry

DEFAULT_INNER_RADIUS = 2


def tilted(
    path: Path,
    frame: gp_Ax2,
    route: str,
    audit: dict[str, object],
    inner: float,
) -> dict[str, object]:
    """Return volume and pressure measurements in the tilted tube frame."""
    if route == "gmsh":
        xyz, cells, faces, tags = gmsh_quadratic(path, 0.75)
    else:
        generate = {
            "native": meshers.generate_cad,
            "full-radial": partial(prototype, radial_control=True, audit=audit),
            "full": partial(prototype, audit=audit),
            "sector": partial(prototype, reindex=True, audit=audit),
        }[route]
        mesh = generate(path, method="revolution", size=0.75, order=2)
        xyz, cells, faces, tags = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    volume = cell_geometry(xyz[cells]).sum()
    basis = [v.Coord() for v in (frame.XDirection(), frame.YDirection(), frame.Direction())]
    local = (xyz - frame.Location().Coord()) @ np.array(basis).T
    with patch.multiple(tube, INNER=inner, OUTER=4.0, HEIGHT=3.0):
        return dict(volume_mm3=volume, **solve_tube(local, cells, faces, tags))


def _solve_case(
    path: Path,
    angle: float | None,
    route: str,
    inner: float,
    audit: dict,
) -> dict[str, object]:
    if angle is None:
        generate = (
            partial(prototype, reindex=True, audit=audit)
            if route == "sector"
            else meshers.generate_cad
        )
        with patch.object(meshers, "generate_cad", generate):
            return case(
                path,
                route if route.startswith("gmsh") else "revolution",
                1.125 if route.startswith("gmsh") else 0.9375,
                None,
            )
    shape, frames = _offset_bore(0, angle)
    if inner != DEFAULT_INNER_RADIUS:
        outer, bore = [
            primitives.BRepPrimAPI_MakeCylinder(frame, radius, 3).Shape()
            for frame, radius in zip(frames, (4, inner), strict=True)
        ]
        shape = ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(outer, bore).Shape()
    _write(shape, path)
    return tilted(path, frames[0], route, audit, inner)


def _check_conflict(path: Path, rows: list[dict]) -> None:
    # Inject incompatible original endpoints on a real sewn shared rim.
    frame, groups = phase.constraints_for(path)
    shared = next(group for group in groups.values() if len(group) > 1)
    tag, point = shared[-1]
    shared[-1] = tag, gp_Pnt(point.X() + 0.001, point.Y(), point.Z())
    with patch.object(phase, "constraints_for", return_value=(frame, groups)):
        try:
            prototype(path, method="revolution", reindex=True, size=0.9375, order=2)
        except ValueError as exc:
            if "Distinct trim endpoints" not in str(exc):
                raise
            rows.append({"case": "injected shared-rim conflict", "rejection": str(exc)})
        else:
            msg = "Accepted conflicting trim endpoints"
            raise AssertionError(msg)


def _check_budgets(path: Path, size: float, count: int, audit: dict) -> None:
    for budget in (count, count - 1):
        try:
            result = prototype(
                path,
                method="revolution",
                reindex=True,
                order=2,
                size=size,
                max_tetrahedra=budget,
            )
            outcome = len(result.tetrahedra)
        except (ValueError, RuntimeError) as exc:
            outcome = str(exc)
        audit.setdefault("budget_outcomes", {})[budget] = outcome


def main() -> None:
    """Record the seam rotation, pressure and budget experiments."""
    corpus = Path("benchmarks/cad/corpus")
    rows = []
    pitch = math.tau / 34
    angles = (1.21e-9, 0.717, -2.5 * pitch - 1e-7, -2.5 * pitch, -2.5 * pitch + 1e-7, math.pi)
    with TemporaryDirectory() as folder, Job(parts=["routes"]) as job, job.part("routes") as part:
        cases = [
            (None, r, 2, ext)
            for ext in ("iges", "step")
            for r in ("native", "sector", "gmsh-sewn" if ext == "iges" else "gmsh")
        ]
        cases += [(a, r, 2, "step") for a in angles for r in ("native", "full", "sector", "gmsh")]
        cases += [(-2.5 * pitch, r, 3.8, "step") for r in ("native", "sector", "gmsh")]
        cases += [(math.tau - 1e-7, r, 2, "step") for r in ("native", "sector", "gmsh")]
        for i, (angle, route, inner, ext) in enumerate(cases):
            part.update(i / len(cases), f"{route} pressure solve", case=i + 1, force=True)
            start = perf_counter()
            audit = {}
            path = (
                corpus / f"oblique-transfer.{ext}" if angle is None else Path(folder) / "tube.step"
            )
            try:
                row = _solve_case(path, angle, route, inner, audit)
            except (ValueError, RuntimeError) as exc:
                row = {"failure": str(exc)}
            elapsed = perf_counter() - start
            if route == "sector" and ("cells" in row or "tetrahedra" in row):
                _check_budgets(
                    path,
                    0.9375 if angle is None else 0.75,
                    row.get("tetrahedra", row.get("cells")),
                    audit,
                )
            if angle is None and "compliance" in row:
                ref = json.loads((corpus / "2026-12-01-sleeve-transfer.json").read_text())[
                    "reference"
                ]
                target, allowance = ref["compliance"][-1], ref["allowance"]
                error = (abs(row["compliance"] - target) + allowance) / (target - allowance)
                row.update(
                    relative_error=error,
                    accepted=error <= MAX_COMPLIANCE_ERROR
                    and row["residual"] <= MAX_RELATIVE_RESIDUAL,
                )
                row["status"] = "accepted" if row["accepted"] else "failed"
            rows.append(
                dict(
                    angle=angle,
                    inner=inner,
                    export=ext,
                    route=route,
                    audit=audit,
                    elapsed_s=elapsed,
                    **row,
                ),
            )
            (corpus / "2026-12-01-sleeve-continuous.json").write_text(
                json.dumps(rows, indent=2) + "\n",
            )
        _check_conflict(corpus / "oblique-transfer.iges", rows)
        (corpus / "2026-12-01-sleeve-continuous.json").write_text(json.dumps(rows, indent=2) + "\n")
        part.update(1, "Finished pressure solves", cases=len(rows), force=True)


if __name__ == "__main__":
    main()
