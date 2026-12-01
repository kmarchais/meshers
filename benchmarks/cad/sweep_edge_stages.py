# ruff: ignore[implicit-namespace-package]
"""Run the Linux-instrumented prototype once per process to isolate numbering RSS."""

import json
import os
import resource
import subprocess
import sys
from pathlib import Path

from pueue_progress import Job

from benchmarks.cad.sweep_edge_profile import BUDGET, SIZES


def generate(case, size):
    import meshers

    path = Path(__file__).parent / "fixtures" / case
    options = dict(method="prism" if case.startswith("notch") else "annular", size=size, order=2)
    try:
        meshers.generate_cad(path, max_tetrahedra=10, **options)
    except ValueError as exc:
        budget_error = str(exc)
    else:
        raise AssertionError("Expected the ten-cell budget to reject this mesh")
    mesh = meshers.generate_cad(path, max_tetrahedra=BUDGET, **options)
    print(
        json.dumps(
            dict(
                budget_error=budget_error,
                cells=len(mesh.tetrahedra),
                complete_peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            )
        )
    )


def main():
    if len(sys.argv) == 3:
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
                            (2 * i + j) / (2 * len(SIZES)), variant, size_mm=size, force=True
                        )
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
                        proc = subprocess.run(
                            cmd, env=env, capture_output=True, text=True, check=True
                        )
                        report = json.loads(proc.stdout.strip().splitlines()[-1])
                        (line,) = [
                            s for s in proc.stderr.splitlines() if s.startswith("EDGE_PROFILE ")
                        ]
                        _, seconds, before, after = line.split()
                        rows[f"{case}/{size}/{variant}"] = dict(
                            seconds=float(seconds),
                            before_peak_kib=int(before),
                            after_peak_kib=int(after),
                            **report,
                        )
                        Path(sys.argv[1]).write_text(json.dumps(rows, indent=2) + "\n")
                job.result(case, sizes=len(SIZES))


if __name__ == "__main__":
    main()
