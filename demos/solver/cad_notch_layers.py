# Copyright (c) 2026 Kevin Marchais
"""Screen axial counts and Gmsh bulk sizes, then repeat selected settings on six exchanges."""

from __future__ import annotations

import argparse
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolated solver workers.
import sys
import tempfile
from operator import itemgetter
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

from pueue_progress import Job

if TYPE_CHECKING:
    from meshers import Mesh


def measure(args: argparse.Namespace) -> None:
    """Solve one exchange with the existing curved notch worker."""
    import cad_notch_curved as study  # ruff: ignore[import-outside-top-level] - worker RSS.
    import cad_notch_sizing as sizing  # ruff: ignore[import-outside-top-level] - worker RSS.

    shape, ext, route, setting = args.case
    spacing = setting
    study.TARGET = 0.005
    if route == "prism":
        spacing, separator, layers = setting.partition("/")
        if separator:
            setting = layers
        else:
            spacing = "0.8"
        os.environ["NOTCH_BENCH_LAYERS"] = setting
        generate = study.meshers.generate_cad

        def checked(*values: object, **options: object) -> Mesh:
            mesh = generate(*values, **options)
            if mesh.diagnostics["layers"] != int(setting):
                msg = "Native layer count differs from the requested benchmark setting"
                raise RuntimeError(msg)
            return mesh

        study.meshers.generate_cad = checked
    args.case = (shape, ext, route, spacing)
    sizing.run(args)


def campaign(args: argparse.Namespace) -> None:
    """Select passing settings on IGES and replay them in fresh processes."""
    screen = [("prism", str(n)) for n in (1, 2, 3, 4, 5)]
    screen += [("gmsh", s) for s in ("0.8", "0.9", "1.0", "1.1", "1.2")]
    if args.cap_screen:
        layers = (1,) if args.aligned else (2, 3, 4)
        screen = [
            ("prism", f"{size}/{n}") for size in (0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0) for n in layers
        ]
        screen += [("gmsh", size) for size in ("0.9", "0.95", "1.0", "1.05", "1.1", "1.15")]
    if args.refine:
        sizes = (1.25, 1.3, 1.35) if args.aligned else (1.025, 1.05, 1.075, 1.1, 1.125, 1.15, 1.175)
        layers = (1,) if args.aligned else (3, 4)
        screen += [("prism", f"{size}/{n}") for size in sizes for n in layers]
        screen += [
            ("gmsh", size)
            for size in (("1.11", "1.12") if args.aligned else ("0.96", "0.97", "0.98"))
        ]
    cases = [
        (shape, ext) for shape in ("original", "release", "holdout") for ext in ("step", "iges")
    ]
    tuning_shape = "original" if args.aligned else "release"
    if args.aligned:
        cases = [case for case in cases if case[0] == "original"]
    rows = []
    selected = {}
    with tempfile.TemporaryDirectory() as folder, Job(parts=["screen", "repeat"]) as job:
        result = Path(folder) / "worker.json"
        for phase in ("screen", "repeat"):
            trials = [(tuning_shape, "iges", *candidate, 0) for candidate in screen]
            if phase == "repeat":
                trials = [
                    (*case, route, setting, rep)
                    for rep in range(1, 4)
                    for case in cases
                    for route, setting in selected.items()
                ]
            with job.part(phase) as part:
                for i, (shape, ext, route, setting, rep) in enumerate(trials):
                    part.update(
                        i / len(trials),
                        f"{shape} {ext} {route} {setting}",
                        repeat=rep,
                        force=True,
                    )
                    start = perf_counter()
                    proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed worker.
                        [
                            sys.executable,
                            __file__,
                            args.holdout,
                            result,
                            "--case",
                            shape,
                            ext,
                            route,
                            setting,
                        ],
                        check=False,
                        capture_output=True,
                        text=True,
                    )
                    row = (
                        json.loads(result.read_text())
                        if proc.returncode == 0
                        else {"status": "failed", "error": proc.stderr.splitlines()[-3:]}
                    )
                    row.update(
                        shape=shape,
                        format=ext,
                        route=route,
                        setting=setting,
                        repeat=rep,
                        fresh_process_seconds=perf_counter() - start,
                    )
                    rows.append(row)
                    args.output.write_text(json.dumps(rows, indent=2) + "\n")
                job.result(phase, workers=len(trials))
            if phase == "screen":
                for route in ("prism", "gmsh"):
                    passed = [r for r in rows if r["route"] == route and r["status"] == "accepted"]
                    selected[route] = min(
                        passed,
                        key=itemgetter("total_seconds" if args.cap_screen else "free_dofs"),
                    )["setting"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", nargs=4)
    parser.add_argument(
        "--aligned",
        action="store_true",
        help="tune and repeat on the unrotated solid",
    )
    parser.add_argument(
        "--cap-screen",
        action="store_true",
        help="screen cap spacing and minimize audited pipeline time",
    )
    parser.add_argument(
        "--refine",
        action="store_true",
        help="add settings near the measured accuracy cutoff",
    )
    arguments = parser.parse_args()
    (measure if arguments.case else campaign)(arguments)
