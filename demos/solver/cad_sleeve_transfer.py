# Copyright (c) 2026 Kevin Marchais

"""Run the frozen wall-scaled pressure experiment on the oblique sleeve."""

from __future__ import annotations

import json
import os
from importlib.metadata import version
from multiprocessing import get_context
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING
from unittest.mock import patch

import cad_sleeve_local as local
import numpy as np
from cad_sleeve_pressure import meridian, misses_target, pressure_error, solve
from pueue_progress import Job
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import splu

from demos.solver.solver_checks import require
from tools.cad_benchmark import _configuration, _digest  # ruff: ignore[import-private-name] - reuse the archived benchmark configuration and fixture hashes.

if TYPE_CHECKING:
    from scipy.sparse import csr_matrix

POINTS = [
    (2.5, 0),
    (3.75, 0),
    (4, 0),
    (2.5, 1.5),
    (3.75, 1.5),
    (4, 1.5),
    (2.5, 3.5),
    (3.25, 3.5),
    (2.5, 6),
    (3.25, 6),
]
PROFILE = np.array([POINTS[i] for i in (0, 2, 5, 4, 7, 9, 8)])
VOLUME = np.pi * (
    1.5 * 4**2 + 2 * (3.75**2 + 3.75 * 3.25 + 3.25**2) / 3 + 2.5 * 3.25**2 - 6 * 2.5**2
)


def rcm(k: csr_matrix, f: np.ndarray) -> np.ndarray:
    """Return the solution using reverse Cuthill-McKee ordering."""
    p = reverse_cuthill_mckee(k, symmetric_mode=True)
    u = np.empty_like(f)
    u[p] = splu(k[p][:, p].tocsc(), permc_spec="NATURAL").solve(f[p])
    return u


def pressure(
    xyz: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    profile_tags: dict[int, int],
) -> dict[str, object]:
    """Return pressure measurements using the transfer bore area and frozen ordering."""
    row = solve(
        xyz,
        cells,
        faces,
        tags,
        profile_tags,
        expected_bore_area=30 * np.pi,
        linear_solve=rcm,
    )
    row["solver_profile_tags"] = [profile_tags[i] for i in range(len(PROFILE))]
    return row


def case(path: Path, route: str, size: float, fine: float | None) -> dict[str, object]:
    """Return measurements and elapsed time for one transfer trial."""
    start = perf_counter()
    try:
        with (
            patch.object(local.sleeve, "PROFILE", PROFILE),
            patch.object(local.sleeve, "reference", return_value=(VOLUME, None)),
        ):
            row = local.trial(path, route, size, fine, "clamp", band=0.75, pressure=pressure)
    except Exception as exc:  # ruff: ignore[blind-except] - archive third-party failures per trial.
        row = {"status": "failed", "reason": str(exc)}
    row["pipeline_s"] = perf_counter() - start
    return row


def main() -> None:
    """Measure the frozen spacing choices on the transfer fixtures."""
    out = local.CORPUS / "2026-12-01-sleeve-transfer.json"
    cases = []
    for ext in ("step", "iges"):
        path = local.CORPUS / ("oblique-transfer." + ext)
        for route in (
            ["revolution", "gmsh", "gmsh-sewn"] if ext == "iges" else ["revolution", "gmsh"]
        ):
            control, bg, fine = (
                (0.5, 0.625, 0.25) if route == "revolution" else (0.325, 0.75, 0.225)
            )
            cases.extend(
                (path, route, 1.5 * s, f)
                for s, f in [(control, None), (bg, None), (bg, 1.5 * fine)]
            )
    data = {
        "configuration": _configuration(),
        "inputs": {p.name: _digest(p) for p, *_ in cases},
        "runs": [],
    }
    config = data["configuration"]
    config["gmsh_options"].update({"Mesh.ElementOrder": 2, "Mesh.Algorithm3D": 1})
    del config["gmsh_algorithm_3d"], config["gmsh_sweep"]
    config["thread_environment"] = {k: os.getenv(k) for k in config["thread_environment"]}
    config["versions"]["scikit-fem"] = version("scikit-fem")
    for path in Path(__file__).parent.glob("cad_*.py"):
        config["script_sha256"][str(path.relative_to(Path.cwd()))] = _digest(path)
    cases *= 3
    with Job(parts=["reference", "cases"]) as job:
        with job.part("reference") as part:
            values = []
            for level in range(2, 6):
                part.update((level - 2) / 4, "Axisymmetric reference", level=level, force=True)
                values.append(meridian(level, points=POINTS))
            allowance = 2 * abs(values[-1] - values[-2])
            require(
                allowance < abs(values[-2] - values[-3]),
                "Reference refinement failed contraction check",
            )
            data["reference"] = {
                "levels": [2, 3, 4, 5],
                "compliance": values,
                "allowance": allowance,
            }
        with job.part("cases") as part:
            for i, args in enumerate(cases):
                path, route, size, fine = args
                part.update(i / len(cases), route, spacing=size, force=True)
                with get_context("spawn").Pool(1) as pool:
                    row = pool.apply(case, args)
                if "compliance" in row:
                    error = pressure_error(row["compliance"], values[-1], allowance)
                    row["error_with_allowance"] = error
                    if misses_target(error, row["residual"]):
                        row["status"] = "missed_target"
                data["runs"].append(dict(input=path.name, route=route, size=size, fine=fine, **row))
                out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
