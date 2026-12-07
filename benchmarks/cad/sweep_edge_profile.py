# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Measure generation high-water RSS before validating each mesh in an isolated process."""

import argparse
import hashlib
import json
import resource
import subprocess  # ruff: ignore[suspicious-subprocess-import] - run each benchmark in a fresh Python process.
import sys
from pathlib import Path
from time import perf_counter

from pueue_progress import Job

CASES = ["notch.step", "notch.iges", "tube.step", "tube.iges", "plate.step"]
SIZES = [0.4, 0.25, 0.2]
BUDGET = 1_000_000


def measure(case: str, size: float) -> dict[str, object]:
    """Return wall time, native time, peak RSS and validated geometry for one fixture."""
    import meshers  # ruff: ignore[import-outside-top-level] - load in the measured worker.
    import numpy as np  # ruff: ignore[import-outside-top-level] - load in the measured worker.

    from benchmarks.cad.profile_tet10 import FIXTURES, validate_tet10  # ruff: ignore[import-outside-top-level] - load in the measured worker.

    path = FIXTURES / case
    method = "annular" if path.stem == "tube" else "prism"
    times = []
    repetitions = 4
    for repeat in range(repetitions):
        start = perf_counter()
        mesh = meshers.generate_cad(path, method=method, size=size, order=2, max_tetrahedra=BUDGET)
        times.append([perf_counter() - start, mesh.diagnostics["native_mesh_seconds"]])
        if repeat == 0:
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if repeat + 1 < repetitions:
            del mesh
    arrays = {}
    for key, value in vars(mesh).items():
        if isinstance(value, np.ndarray):
            arrays[key] = hashlib.sha256(value.tobytes()).hexdigest()
    arrays["periodic_pairs"] = [
        hashlib.sha256(a.tobytes()).hexdigest() for a in mesh.periodic_pairs
    ]
    result = validate_tet10(mesh, path.stem, single_thread=False)
    return dict(times_complete_native_s=times, peak_kib=rss, hashes=arrays, **result)


def main() -> None:
    """Run isolated measurements and write the results after each case."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case")
    parser.add_argument("--size", type=float)
    args = parser.parse_args()
    if args.case:
        print(json.dumps(measure(args.case, args.size)))  # ruff: ignore[print] - JSON worker protocol.
        return
    rows = {}
    with Job(parts=CASES) as job:
        for case in CASES:
            with job.part(case) as part:
                for i, size in enumerate(SIZES):
                    part.update(
                        i / len(SIZES),
                        "Generate and validate Tet10",
                        size_mm=size,
                        force=True,
                    )
                    cmd = [
                        sys.executable,
                        "-m",
                        "benchmarks.cad.sweep_edge_profile",
                        str(args.output),
                        "--case",
                        case,
                        "--size",
                        str(size),
                    ]
                    proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed Python benchmark module.
                        cmd,
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    rows[f"{case}/{size}"] = (
                        json.loads(proc.stdout.strip().splitlines()[-1])
                        if not proc.returncode
                        else {"error": proc.stderr[-1500:]}
                    )
                    args.output.write_text(json.dumps(rows, indent=2) + "\n")
                job.result(case, sizes=len(SIZES))


if __name__ == "__main__":
    main()
