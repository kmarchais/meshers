# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Run the Linux-instrumented prototype once per process to isolate numbering RSS."""

import json
import os
import resource
import subprocess  # ruff: ignore[suspicious-subprocess-import] - run each benchmark in a fresh Python process.
import sys
from pathlib import Path

import meshers
from pueue_progress import Job

from benchmarks.cad.coordinate_holdout import budget_rejection
from benchmarks.cad.sweep_edge_profile import BUDGET, SIZES


def generate(case: str, size: float) -> None:
    """Check the budget rejection and emit the successful mesh size and peak RSS."""
    path = Path(__file__).parent / "fixtures" / case
    options = {
        "method": "prism" if case.startswith("notch") else "annular",
        "size": size,
        "order": 2,
    }
    budget_error = budget_rejection(path, options, 10)
    mesh = meshers.generate_cad(path, max_tetrahedra=BUDGET, **options)
    print(  # ruff: ignore[print] - JSON worker protocol.
        json.dumps(
            {
                "budget_error": budget_error,
                "cells": len(mesh.tetrahedra),
                "complete_peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            },
        ),
    )


def _run_variant(case: str, size: float, variant: str) -> dict:
    env = os.environ.copy()
    env.pop("SWEEP_PROFILE_BASE", None)
    if variant == "base":
        env["SWEEP_PROFILE_BASE"] = "1"
    cmd = [
        sys.executable,
        "-m",
        "benchmarks.cad.sweep_edge_stages",
        case,
        str(size),
    ]
    proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed Python benchmark module.
        cmd,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    report = json.loads(proc.stdout.strip().splitlines()[-1])
    (line,) = [s for s in proc.stderr.splitlines() if s.startswith("EDGE_PROFILE ")]
    _, seconds, before, after = line.split()
    return dict(
        seconds=float(seconds),
        before_peak_kib=int(before),
        after_peak_kib=int(after),
        **report,
    )


WORKER_ARGUMENTS = 2


def main() -> None:
    """Run isolated measurements and write the results after each case."""
    if len(sys.argv[1:]) == WORKER_ARGUMENTS:
        generate(sys.argv[1], float(sys.argv[2]))
        return
    cases = ["notch.step", "tube.step"]
    rows = {}
    with Job(parts=cases) as job:
        for case in cases:
            with job.part(case) as part:
                for i, size in enumerate(SIZES):
                    for j, variant in enumerate(("trial", "base")):
                        part.update(
                            (2 * i + j) / (2 * len(SIZES)),
                            variant,
                            size_mm=size,
                            force=True,
                        )
                        rows[f"{case}/{size}/{variant}"] = _run_variant(case, size, variant)
                        Path(sys.argv[1]).write_text(
                            json.dumps(rows, indent=2) + "\n",
                            encoding="utf-8",
                        )
                job.result(case, sizes=len(SIZES))


if __name__ == "__main__":
    main()
