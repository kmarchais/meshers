# Copyright (c) 2026 Kevin Marchais
"""Train local sizes on upright STEP and freeze them before the rotated fixtures."""

from __future__ import annotations

import itertools
import json
import multiprocessing
import os
import sys
from importlib.metadata import version
from pathlib import Path
from statistics import median
from typing import TYPE_CHECKING
from unittest.mock import patch

import cad_sleeve_quadratic as sleeve
import numpy as np
from cad_sleeve_pressure import meridian, misses_target, pressure_error, solve
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job, Part

from tools.cad_benchmark import _configuration, _digest  # ruff: ignore[import-private-name] - reuse the archived benchmark configuration and fixture hashes.
from tools.cad_reference import revolution as _cad_revolution

if TYPE_CHECKING:
    from collections.abc import Callable
    from types import ModuleType

    from tools.cad_reference.revolution import _Meridian

REPEATS = 3
REFINEMENT_WIDTH_MM = 0.5

CORPUS = Path("benchmarks/cad/corpus")


def distance(zone: str, r: float | np.ndarray, z: float | np.ndarray) -> float | np.ndarray:
    """Return the meridian distance to the chosen refinement region."""
    if zone == "clamp":
        return abs(z)
    if zone == "bore":
        return abs(r - 2)
    return np.hypot(r - 3.5, z - 2)


def trial(  # ruff: ignore[too-many-arguments] - the transfer study overrides the spacing band and pressure callback.
    path: Path,
    route: str,
    size: float,
    fine: float | None,
    zone: str,
    *,
    band: float = 1.0,
    pressure: sleeve.PressureSolve = solve,
) -> dict[str, object]:
    """Return sleeve measurements with local spacing on the selected region."""
    oblique = path.name.startswith("oblique")
    if not fine:
        return sleeve.evaluate(path, route, size, oblique=oblique, pressure=pressure)
    inverse = gp_Trsf()
    if oblique:
        inverse.SetRotation(gp_Ax1(gp_Pnt(3, -1, 2), gp_Dir(1, 2, -3)), -0.81)

    def spacing(x: float, y: float, z: float) -> float:
        x, y, z = gp_Pnt(x, y, z).Transformed(inverse).Coord()
        d = distance(zone, np.hypot(x, y), z)
        return fine + (size - fine) * min(d / band, 1.0)

    read = _cad_revolution.read_revolution

    def sampled(  # ruff: ignore[too-many-locals] - preserve the meridian frame, edge ordering and labels during subdivision.
        path: Path,
        size: float,
        max_tetrahedra: int,
        chord_tolerance: float | None,
    ) -> tuple[_Meridian, tuple[float, float, float] | None]:
        section, torus = read(path, size, max_tetrahedra, chord_tolerance)
        origin, axis, radial, rz, segments, tags, seams = section
        edges, labels = [], []
        for (i, j), tag in zip(segments, tags, strict=True):
            a, b = np.array(rz[i]), np.array(rz[j])
            r, z = (a + b) / 2
            xyz = origin + np.array(axis) * z + np.array(radial) * r
            count = int(np.ceil(np.linalg.norm(b - a) / spacing(*xyz) - 1e-10))
            chain = [i]
            for k in range(1, count):
                chain.append(len(rz))
                rz.append(tuple(a + (b - a) * k / count))
            chain.append(j)
            edges.extend(itertools.pairwise(chain))
            labels.extend([tag] * (len(chain) - 1))
        return (origin, axis, radial, rz, edges, labels, seams), torus

    generate = sleeve.gmsh_quadratic

    def gmsh_local(
        path: Path,
        size: float,
        prepare: Callable[[ModuleType], None] | None = None,
        **kwargs: object,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        def configure(g: ModuleType) -> None:
            if prepare:
                prepare(g)
            g.option.setNumber("Mesh.MeshSizeMin", fine)
            g.model.mesh.setSizeCallback(lambda _dim, _tag, x, y, z, _lc: spacing(x, y, z))

        return generate(path, size, prepare=configure, **kwargs)

    with (
        patch.object(_cad_revolution, "read_revolution", sampled),
        patch.object(sleeve.meshers, "generate_cad", _cad_revolution.generate_revolution),
        patch.object(sleeve, "gmsh_quadratic", gmsh_local),
    ):
        return sleeve.evaluate(path, route, size, oblique=oblique, pressure=pressure)


def _train(
    part: Part,
    measure: Callable[[Path, str, float, float | None], None],
    result: dict,
) -> None:
    runs = result["runs"]
    path = CORPUS / "stepped-sleeve.step"
    for i, (route, uniform) in enumerate((("revolution", 1.0), ("gmsh", 0.65))):
        scores = []
        for j, (size, fine) in enumerate((
            (uniform, None),
            (1.0, 0.45),
            (1.25, 0.5),
            (1.5, 0.45),
        )):
            times = []
            for repeat in range(REPEATS):
                part.update((i * 12 + j * 3 + repeat) / 24, route, spacing=size, force=True)
                measure(path, route, size, fine)
                if runs[-1]["status"] == "accepted":
                    times.append(runs[-1]["total_s"])
            if fine and len(times) == REPEATS:
                scores.append((median(times), size, fine))
        result["frozen"][route] = min(scores)[1:] if scores else (1.0, 0.45)


def _replay_uniform(
    trained: dict,
    measure: Callable[[Path, str, float, float | None], None],
) -> None:
    cases = sorted({(row["input"], row["route"]) for row in trained["runs"]})
    with Job(parts=[name + route for name, route in cases]) as job:
        for name, route in cases:
            with job.part(name + route) as part:
                size = trained["frozen"][route.split("-")[0]][0]
                for repeat in range(REPEATS):
                    part.update(
                        repeat / 3,
                        "Uniform background spacing",
                        spacing=size,
                        force=True,
                    )
                    measure(CORPUS / name, route, size, None)


def _score(row: dict, target: float, allowance: float) -> None:
    if "compliance" in row:
        error = pressure_error(row["compliance"], target, allowance)
        row["relative_error_with_allowance"] = error
        row["total_s"] = sum(row[k] for k in ("generation_s", "assembly_s", "solve_s"))
        if misses_target(error, row["residual"]):
            row["status"] = "missed_target"


def main() -> None:
    """Train local spacings and replay them on the rotated fixtures."""
    out = Path(sys.argv[1])
    baseline = json.loads((CORPUS / "2026-12-01-sleeve-pressure.json").read_text())
    reference = baseline["reference"]
    target, allowance = reference["compliance"][-1], reference["allowance"]
    config = _configuration()
    config["gmsh_options"].update({"Mesh.ElementOrder": 2, "Mesh.Algorithm3D": 1})
    del config["gmsh_sweep"], config["gmsh_algorithm_3d"]
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config["versions"]["scikit-fem"] = version("scikit-fem")
    result = {
        "configuration": config,
        "reference": reference,
        "localization": {},
        "frozen": {},
        "runs": [],
        "inputs": {p.name: _digest(p) for p in CORPUS.glob("*stepped-sleeve.*")},
    }
    runs = result["runs"]

    def measure(path: Path, route: str, size: float, fine: float | None) -> None:
        try:
            with multiprocessing.get_context("spawn").Pool(1) as pool:
                row = pool.apply_async(trial, (path, route, size, fine, zone)).get(240)
            _score(row, target, allowance)
        except Exception as exc:  # ruff: ignore[blind-except] - archive third-party failures per trial.
            row = {"status": "failed", "reason": str(exc)}
        runs.append(dict(input=path.name, route=route, size=size, fine=fine, **row))
        out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    if sys.argv[2:]:
        # Measure the effect of subdivision at each selected background spacing.
        trained = json.loads(Path(sys.argv[2]).read_text(encoding="utf-8"))
        zone = trained["zone"]
        result["frozen"] = trained["frozen"]
        result["zone"] = zone
        _replay_uniform(trained, measure)
        return

    with Job(parts=["localize", "train", "validate"]) as job:
        with job.part("localize") as part:
            for i, zone in enumerate(("clamp", "bore", "shoulder")):
                part.update(i / 3, zone, force=True)
                result["localization"][zone] = meridian(
                    3,
                    lambda r, z, zone=zone: distance(zone, r, z) < REFINEMENT_WIDTH_MM,
                )
            zone = max(result["localization"], key=result["localization"].get)
            result["zone"] = zone
        with job.part("train") as part:
            _train(part, measure, result)
            out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        with job.part("validate") as part:
            cases = [
                (p, route, size, fine)
                for p in sorted(CORPUS.glob("*stepped-sleeve.*"))
                if p.name != "stepped-sleeve.step"
                for route in (
                    ["revolution", "gmsh", "gmsh-sewn"]
                    if p.suffix == ".iges"
                    else ["revolution", "gmsh"]
                )
                for size, fine in (
                    (1.0 if route == "revolution" else 0.65, None),
                    result["frozen"][route.split("-")[0]],
                )
            ]
            for i, case in enumerate(cases * 3):
                part.update(i / (3 * len(cases)), case[0].name, spacing=case[2], force=True)
                measure(*case)


if __name__ == "__main__":
    main()
