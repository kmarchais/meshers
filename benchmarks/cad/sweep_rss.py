# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Measure a fresh complete call before loading validation dependencies (Linux)."""

import hashlib
import json
import os
import resource
import subprocess  # ruff: ignore[suspicious-subprocess-import] - run each benchmark in a fresh Python process.
import sys
from pathlib import Path
from time import perf_counter

from pueue_progress import Job

HERE = Path(__file__).parent
REFERENCE = HERE / "2026-12-01/sweep-edges/measurements.json"


def worker(case: str) -> None:
    """Measure one fixture in this process and write its JSON record to stdout.

    Raises:
        AssertionError: The generated arrays differ from the reference digests.
    """
    import meshers  # ruff: ignore[import-outside-top-level] - load in the measured worker.
    import numpy as np  # ruff: ignore[import-outside-top-level] - load in the measured worker.

    from benchmarks.cad.coordinate_holdout import check_budget, check_geometry  # ruff: ignore[import-outside-top-level] - load in the measured worker.

    options = {"method": "annular" if case == "tube.step" else "prism", "size": 0.2, "order": 2}
    path = HERE / "fixtures" / case
    times = []
    repetitions = 4
    for repeat in range(repetitions):
        start = perf_counter()
        mesh = meshers.generate_cad(path, max_tetrahedra=1_000_000, **options)
        times.append(perf_counter() - start)
        if repeat == 0:
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            returned = [
                line
                for line in Path("/proc/self/status").read_text(encoding="utf-8").splitlines()
                if line.startswith(("VmRSS:", "VmHWM:"))
            ]
            os.environ.pop("SWEEP_TRACE", None)
        if repeat + 1 < repetitions:
            del mesh
    hashes = {
        key: hashlib.sha256(value).hexdigest()
        for key, value in vars(mesh).items()
        if isinstance(value, np.ndarray)
    }
    hashes["periodic_pairs"] = [
        hashlib.sha256(a.tobytes()).hexdigest() for a in mesh.periodic_pairs
    ]
    ref = json.loads(REFERENCE.read_text())["runs"]["base"][case + "/0.2"]
    if hashes != ref["hashes"]:
        msg = f"Mesh digests differ from reference for {case}"
        raise AssertionError(msg)
    cells = len(mesh.tetrahedra)
    geometry = None
    if "SWEEP_COMPACT" in os.environ and "SWEEP_PROFILE_BASE" not in os.environ:
        # Import validation dependencies only after recording the RSS measurement.
        from benchmarks.cad.profile_tet10 import validate_tet10  # ruff: ignore[import-outside-top-level]

        geometry = validate_tet10(mesh, path.stem, single_thread=True)
        check_geometry(geometry, volume_tolerance=4e-7)
    del mesh
    error = check_budget(path, options, cells)
    print(  # ruff: ignore[print] - JSON worker protocol.
        json.dumps(
            {
                "times": times,
                "peak_kib": peak,
                "returned": returned,
                "geometry": geometry,
                "hashes": hashes,
                "cells": cells,
                "rejection": error,
            },
        ),
    )


def _run_variant(case: str, variant: str, *, trace: bool) -> dict:
    env = os.environ.copy()
    for key in ("SWEEP_TRACE", "SWEEP_PROFILE_BASE", "SWEEP_COMPACT"):
        env.pop(key, None)
    if trace:
        env["SWEEP_TRACE"] = "1"
    if variant in {"base", "compact"}:
        env["SWEEP_PROFILE_BASE"] = "1"
    if variant in {"compact", "combined"}:
        env["SWEEP_COMPACT"] = "1"
    proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed Python benchmark module.
        [sys.executable, "-m", "benchmarks.cad.sweep_rss", "--worker", case],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    result = json.loads(proc.stdout.strip().splitlines()[-1])
    if trace:
        result["trace"] = proc.stderr.split("RSS numpy")[0].splitlines()
        result["numpy"] = next(s for s in proc.stderr.splitlines() if s.startswith("RSS numpy"))
    return result


WORKER_ARGUMENTS = 2


def main() -> None:
    """Run isolated measurements and write the results after each case."""
    if len(sys.argv[1:]) == WORKER_ARGUMENTS:
        worker(sys.argv[2])
        return
    cases = ["notch.step", "tube.step", "plate.step"]
    trace = "SWEEP_TIMING_ONLY" not in os.environ
    results = {}
    with Job(parts=cases) as job:
        for index, case in enumerate(cases):
            variants = ["base", "compact", "stencil", "combined"]
            if bool(index % 2) == trace:
                variants.reverse()
            with job.part(case) as part:
                for i, variant in enumerate(variants):
                    part.update(i / 4, variant, size_mm=0.2, force=True)
                    result = _run_variant(case, variant, trace=trace)
                    results[case + "/" + variant] = result
                    Path(sys.argv[1]).write_text(
                        json.dumps(results, indent=2) + "\n",
                        encoding="utf-8",
                    )
                job.result(case, variants=4)


if __name__ == "__main__":
    main()
