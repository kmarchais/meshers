# Copyright (c) 2026 Kevin Marchais

"""Measure radial subdivision of two hash-pinned visibility-kernel fan meshes."""

from __future__ import annotations

import argparse
import json
import multiprocessing
import subprocess  # ruff: ignore[suspicious-subprocess-import] - measured Rust driver.
import time
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from cad_t20 import CASE, ROOT, solve_energy
from pueue_progress import Job

from tools.cad_benchmark import FIXTURES, _configuration, _digest  # ruff: ignore[import-private-name] - archived controls.
from tools.cad_partition import RELATIVE_DISTANCE_LIMIT, _check_geometry, _inspect, _wheel_files  # ruff: ignore[import-private-name] - use original geometry criteria.

if TYPE_CHECKING:
    from multiprocessing.connection import Connection

    from pueue_progress import Part

TIMEOUT_SECONDS = 180
KEYS = ("points", "tetrahedra", "surface", "boundary_tags")
RADII = (0.32, 0.60, 0.82)


def _evaluate(  # ruff: ignore[too-many-locals] - keep measured stages and audit together.
    setting: tuple[str, int, tuple[float, ...]],
    archive_dir: Path,
    binary: Path,
    progress: Connection,
) -> dict:
    case, level, radii = setting
    replay = json.loads((ROOT / "benchmarks/cad/partition/2026-12-01-replay.json").read_text())
    divisions = 3 if case == CASE else 4
    old = next(r for r in replay["runs"] if r["case"] == case and r["divisions"] == divisions)
    archive = archive_dir / old["archive"]["name"]
    step = _wheel_files()[0][CASE] if case == CASE else FIXTURES / case
    if _digest(archive) != old["archive"]["sha256"] or _digest(step) != old["sha256"]:
        msg = "Archived fan or STEP digest mismatch"
        raise ValueError(msg)
    with np.load(archive) as mesh:
        arrays = tuple(mesh[k] for k in KEYS)
    progress.send((0.1, "Subdivide the archived mesh"))
    start = time.perf_counter()
    if radii or level:
        request = {k: a.tolist() for k, a in zip(KEYS, arrays, strict=True)}
        proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - executable selected on command line.
            [binary, str(level), *map(str, radii)],
            input=json.dumps(request),
            text=True,
            capture_output=True,
            check=True,
            timeout=120,
        )
        response = json.loads(proc.stdout)
        arrays = tuple(np.asarray(response[k]) for k in KEYS)
    elapsed = time.perf_counter() - start
    progress.send((0.25, "Audit tagged tetrahedra and check tube pressure"))
    cad = _inspect(step)
    audit = {
        "case": case,
        "boundary_limit_mm": cad["max_extent_mm"] * RELATIVE_DISTANCE_LIMIT,
    }
    _check_geometry(step, cad, arrays, audit)
    generation = old["inspection_and_generation_seconds"]
    if case == CASE:
        progress.send((0.85, "Solve t20 elasticity"))
        result = solve_energy(step, arrays, audit, generation, elapsed)
    else:
        pressure = audit.get("tube_pressure", {})
        result = {
            "geometry": audit,
            "generation_seconds": generation,
            "refinement_seconds": elapsed,
            "status": "accepted" if pressure.get("accepted") else "missed_target",
        }
        if "reason" in pressure:
            result["status"] = "pressure_rejected"
        if audit["status"] != "ok":
            result["status"] = "geometry_failed"
        if "assembly_seconds" in pressure:
            result["generation_through_solve_seconds"] = (
                generation + elapsed + pressure["assembly_seconds"] + pressure["solve_seconds"]
            )
    return dict(
        result,
        archive_sha256=_digest(archive),
        step_sha256=_digest(step),
    )


def _run(
    setting: tuple[str, int, tuple[float, ...]],
    archive_dir: Path,
    binary: Path,
    part: Part,
) -> dict:
    ctx = multiprocessing.get_context("spawn")
    receive, send = ctx.Pipe(duplex=False)
    with receive, send, ctx.Pool(1) as pool:
        pending = pool.apply_async(
            _evaluate,
            (setting, archive_dir, binary, send),
        )
        started = time.monotonic()
        fraction, message = 0, "Read pinned archive"
        while not pending.ready():
            if receive.poll(2):
                fraction, message = receive.recv()
            elapsed = time.monotonic() - started
            part.update(fraction, message, elapsed_s=round(elapsed), inner_shells=len(setting[2]))
            if elapsed >= TIMEOUT_SECONDS:
                msg = "Case exceeded 180 seconds"
                raise TimeoutError(msg)
        return pending.get()


def main() -> None:
    """Compare the archived fan, radial variants and tube holdout."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_dir", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fine", action="store_true", help="Try a second shell subdivision")
    args = parser.parse_args()
    settings = [
        (case, level, radii)
        for case in (CASE, "tube.step")
        for level, radii in ((0, ()), (0, RADII), (1, (0.5,)), (1, RADII))
    ]
    if args.fine:
        settings = [(case, 2, (0.38, 0.72)) for case in (CASE, "tube.step")]
    labels = [f"{case} skin {level} inner shells {len(radii)}" for case, level, radii in settings]
    result = {
        "configuration": _configuration(),
        "binary_sha256": _digest(args.binary),
        "runs": [],
    }
    for source in (
        "demos/solver/cad_radial.py",
        "crates/meshers-core/examples/cad_radial_fan.rs",
        "demos/solver/cad_t20.py",
        "tools/cad_partition.py",
        "tools/cad_corpus.py",
    ):
        result["configuration"]["script_sha256"][source] = _digest(ROOT / source)
    with Job(parts=labels) as job:
        for (case, level, radii), label in zip(settings, labels, strict=True):
            with job.part(label) as part:
                part.update(
                    0,
                    "Audit geometry and solve elasticity",
                    inner_shells=len(radii),
                    force=True,
                )
                try:
                    row = _run((case, level, radii), args.archive_dir, args.binary, part)
                except Exception as exc:  # ruff: ignore[blind-except] - preserve failed cases.
                    row = {"status": "failed", "reason": str(exc)}
                result["runs"].append(dict(case=case, shell_level=level, radii=radii, **row))
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
