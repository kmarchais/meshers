# Copyright (c) 2026 Kevin Marchais
"""Screen on release exchanges and repeat locked controls in alternating order."""

import argparse
import itertools
import json
import subprocess  # ruff: ignore[suspicious-subprocess-import] - Isolate solver measurements in fresh interpreters.
import sys
import tempfile
from pathlib import Path
from time import monotonic

import cad_notch_bending_stress as bending
from pueue_progress import Job

from demos.solver.solver_checks import require

ARCHIVE = Path("benchmarks/cad/partition/2026-12-01-notch-bending-stress.json")
CONTROLS = [("prism", 1.3, 3, 0), ("gmsh", 1.1, 0, 0)]
SETTINGS = (
    CONTROLS
    + [
        ("prism", size, layers, 0)
        for size, layers in itertools.product((1.6, 2, 2.5, 3), (2, 3, 4))
    ]
    + [
        ("gmsh-local", bulk, wall, extent)
        for bulk, wall, extent in itertools.product((1.5, 2), (0.65, 0.85), (1.5, 3))
    ]
)
FORMATS = ("step", "iges")
SHAPES = ("release", "holdout", "original")


def _select_pairs(rows: list[dict]) -> list[list[int]]:
    pairs = []
    for control in range(2):
        candidates = []
        for index in range(2, len(SETTINGS)):
            if SETTINGS[index][0].split("-")[0] != CONTROLS[control][0]:
                continue
            group = [r for r in rows if int(r["case"][2]) == index]
            if all(r.get("accepted") for r in group):
                candidates.append((max(r["free_dofs"] for r in group), index))
        if candidates:
            pairs.append([control, min(candidates)[1]])
    return pairs


def _measure_case(args: argparse.Namespace) -> None:
    shape, ext, index = args.case
    route, size, setting, extent = SETTINGS[int(index)]
    row = bending.transfer.measure(
        shape,
        ext,
        0,
        args.holdout,
        settings=[(route, size, setting)],
        solve=bending.solve,
        extent_mm=extent,
    )
    args.output.write_text(json.dumps(row))


def main() -> None:
    """Run the release screen and repeat its finalists, or measure one exchange."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("case", nargs="*")
    args = parser.parse_args()
    if args.case:
        _measure_case(args)
        return
    archive = json.loads(ARCHIVE.read_text(encoding="utf-8"))
    refs = archive["curved_reference"]
    require(bending.resolved(refs), "Archived bending references did not converge")
    config = bending.transfer.cad._configuration()  # ruff: ignore[private-member-access] - Record the common CAD benchmark configuration.
    config["gmsh_options"] = archive["configuration"]["gmsh_options"]
    for field in ("gmsh_algorithm_3d", "gmsh_sweep"):
        config.pop(field)
    data = {"settings": SETTINGS, "configuration": config, "reference": str(ARCHIVE), "runs": []}
    rows = data["runs"]
    started = monotonic()
    total = 2 * len(SETTINGS) + 72
    with tempfile.TemporaryDirectory() as folder, Job() as job:
        worker = Path(folder) / "worker.json"

        def run(phase: str, trial: int, shape: str, ext: str, index: int) -> None:
            count = len(rows)
            job.update(
                count / total,
                f"{phase} {shape} {ext} {SETTINGS[index]}",
                eta_s=(monotonic() - started) * (total - count) / max(1, count),
                workers=count,
                passes=sum(r.get("accepted", False) for r in rows),
                force=True,
            )
            case = [shape, ext, str(index)]
            try:
                subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - Run this script with the current interpreter and an argument vector.
                    [sys.executable, __file__, args.holdout, worker, *case],
                    check=True,
                    capture_output=True,
                    timeout=100,
                )
                row = json.loads(worker.read_text())
                bending.assess(row, refs)
            except subprocess.CalledProcessError as e:
                row = {
                    "error": e.stderr.decode(errors="replace").strip() or f"exit {e.returncode}",
                }
            except subprocess.TimeoutExpired:
                row = {"error": "worker timeout"}
            rows.append(dict(phase=phase, trial=trial, case=case, **row))
            args.output.write_text(json.dumps(data, indent=2) + "\n")

        for index, ext in itertools.product(range(len(SETTINGS)), FORMATS):
            run("screen", 0, "release", ext, index)
        pairs = _select_pairs(rows)
        data["locked_pairs"] = pairs
        total = len(rows) + 18 * sum(map(len, pairs))
        for trial, shape, ext in itertools.product(range(3), SHAPES, FORMATS):
            for pair in pairs:
                order = pair[::-1] if (trial + FORMATS.index(ext)) % 2 else pair
                for index in order:
                    run("repeat", trial, shape, ext, index)
        job.update(1, "Finished", workers=len(rows), force=True)


if __name__ == "__main__":
    main()
