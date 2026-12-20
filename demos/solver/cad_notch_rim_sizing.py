# Copyright (c) 2026 Kevin Marchais
"""Replay explicit Tet4 sizing choices on the Fedoo notch stress probes."""

import argparse
import importlib.metadata
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolate each measured worker.
import sys
import tempfile
from pathlib import Path

import cad_notch_fedoo as study
import numpy as np
from pueue_progress import Job

ENERGY_LIMIT = 0.02
VOLUME_LIMIT = 0.001
DISTANCE_LIMIT_MM = 0.01
NOTCH_FACE_ADJACENCIES = 18
TARGETS = {
    "moderate": (0.20, 0.30),
    "fine": (0.15, 0.20),
    "tight": (0.10, 0.15),
}


def _worker(case: dict, references: Path, holdout: Path, levels: list[int]) -> dict:
    """Measure one mesh against the reference fields in a fresh process.

    Returns:
        Mesh counts, field errors, timings, and tolerances met by this mesh.
    """
    importlib.import_module("gmsh")
    importlib.import_module("meshers")
    if case["shape"] == "tube":
        from cad_tube_rim_fields import worker as pressure  # ruff: ignore[import-outside-top-level] - separate physical problem.

        return pressure(case)
    row = study.trial(
        case["shape"],
        case["format"],
        case["route"],
        None,
        holdout,
        references,
        sizing=(case["size"], case["wall"]),
        extent_mm=case.get("transition", 3),
        rim_growth=case.get("growth"),
        reference_levels=levels,
    )
    reference = json.loads((references / f"ref-{levels[-1]}.json").read_text())
    return assess(row, reference)


def assess(row: dict, reference: dict) -> dict:
    """Apply the same geometry and solution checks to every route.

    Returns:
        The measurements and every target that passed.
    """
    row["energy_error"] = abs(row["energy_Nmm"] / reference["energy_Nmm"] - 1)
    row["wall_moment_error"] = abs(row["hoop_MPa"] / reference["hoop_MPa"] - 1)
    row["volume_error"] = abs(row["volume_mm3"] / (384 - 4.5 * np.pi) - 1)
    fields = row["regions"]
    valid = (
        row.get("rim_on_cad", True)
        and row["energy_error"] <= ENERGY_LIMIT
        and row["volume_error"] <= VOLUME_LIMIT
        and max(row["forward_mm"], row["reverse_mm"]) <= DISTANCE_LIMIT_MM
        and row["feature_tag_pairs"] == NOTCH_FACE_ADJACENCIES
    )
    row["passed"] = [
        name
        for name, (rim, rail) in TARGETS.items()
        if valid
        and fields["notch rim"]["stress_rms_error"] <= rim
        and fields["vertical notch rail"]["stress_rms_error"] <= rail
    ]
    return row


def main() -> None:
    """Read the frozen settings and save each completed worker immediately.

    Raises:
        RuntimeError: One or more workers failed to return measurements.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("references", type=Path)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--worker", type=int)
    parser.add_argument("--phase", help="Study to replay from a multi-phase archive")
    args = parser.parse_args()
    plan = json.loads(args.plan.read_text())
    if args.phase:
        plan = plan["studies"][args.phase]
    cases = plan["cases"]
    levels = plan.get("reference_levels", study.HEX_LEVELS[-2:])
    if args.worker is not None:
        row = _worker(cases[args.worker], args.references, args.holdout, levels)
        args.output.write_text(json.dumps(row, allow_nan=False))
        return
    config = study.transfer.cad._configuration()  # ruff: ignore[private-member-access] - shared CAD inventory.
    config["gmsh_options"].update(study.transfer.plate.IMPORT_OPTIONS)
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config["versions"].update({
        pkg: importlib.metadata.version(pkg) for pkg in ("fedoo", "scikit-fem", "simcoon")
    })
    data = {
        "reference_levels": levels,
        "targets": TARGETS,
        "configuration": config,
        "cases": cases,
        "runs": [],
    }
    if all(case["shape"] == "tube" for case in cases):
        tube = importlib.import_module("cad_tube_rim_fields")
        data["reference"] = "Analytic plane-strain Lamé solution"
        data["reference_levels"] = []
        data["targets"] = {
            "pressure": {
                "expansion_relative": tube.RESPONSE_RTOL,
                "energy_relative": tube.RESPONSE_RTOL,
                "volume_relative": tube.VOLUME_RTOL,
                "two_sided_mm": tube.DISTANCE_TOL_MM,
                "absolute_residual_n": tube.tube.RESIDUAL_ATOL,
            },
        }
    names = [f"{i + 1}/{len(cases)} {c['shape']} {c['route']}" for i, c in enumerate(cases)]
    with Job(parts=names) as job, tempfile.TemporaryDirectory() as temp:
        dest = Path(temp) / "worker.json"
        for i, name in enumerate(names):
            with job.part(name) as part:
                part.update(0, name, size=cases[i]["size"], force=True)
                p = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed local worker.
                    [
                        sys.executable,
                        __file__,
                        args.plan,
                        args.references,
                        args.holdout,
                        dest,
                        "--worker",
                        str(i),
                        *(["--phase", args.phase] if args.phase else []),
                    ],
                    capture_output=True,
                    check=False,
                    text=True,
                )
                row = (
                    json.loads(dest.read_text())
                    if p.returncode == 0
                    else {
                        "error": p.stderr.strip().splitlines()[-1]
                        if p.stderr.strip()
                        else f"Worker exit {p.returncode}",
                    }
                )
                data["runs"].append(row)
                args.output.write_text(json.dumps(data, allow_nan=False) + "\n")
                part.update(1, name, cells=row.get("cells", 0), force=True)
            job.result(name, cells=row.get("cells", 0), passed=len(row.get("passed", [])))
        job.update(1, "Completed stress comparisons", runs=len(cases), force=True)
    failed = sum("error" in row for row in data["runs"])
    if failed:
        message = f"{failed} workers failed. See {args.output}"
        raise RuntimeError(message)


if __name__ == "__main__":
    main()
