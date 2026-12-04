# Copyright (c) 2026 Kevin Marchais
"""Compare local Gmsh sizes with 4 mm native prisms on affine Tet10 cells."""

import argparse
import json
import multiprocessing
import os
from pathlib import Path
from time import perf_counter

from cad_cubic import evaluate
from pueue_progress import Job

from tools.cad_benchmark import _configuration, _digest  # ruff: ignore[import-private-name] - Record the common CAD benchmark configuration.


def worker(case: str, route: str, sizing: dict[str, float]) -> dict:
    """Measure one affine-notch mesh with the requested sizing controls.

    Returns:
        Geometry, solve and cost measurements for the fixture.
    """
    # OCCT's IGES reader writes import statistics directly to stdout.
    with Path(os.devnull).open("w", encoding="utf-8") as quiet:
        os.dup2(quiet.fileno(), 1)
    return evaluate(case, route, 0, 0, frame_study=True, size_mm=4, **sizing)


def configuration() -> dict:
    """Record the options used for the affine Tet10 comparison.

    Returns:
        CAD benchmark configuration and digests of the solver scripts.
    """
    config = _configuration()
    config["gmsh_options"].update({
        "Mesh.ElementOrder": 2,
        "Mesh.SecondOrderLinear": 1,
        "Mesh.Algorithm3D": 1,
        "Mesh.MeshSizeMin": 4,
        "Mesh.MeshSizeMax": 4,
    })
    config["gmsh_curvature_overrides"] = {
        "Mesh.MeshSizeMin": 0,
        "Mesh.MeshSizeFromCurvature": "points_per_circle",
    }
    del config["gmsh_sweep"], config["gmsh_algorithm_3d"]
    for script in ("cad_cubic.py", "cad_notch_gmsh.py", "cad_tube_quadratic.py"):
        path = Path(__file__).with_name(script)
        config["script_sha256"][f"demos/solver/{script}"] = _digest(path)
    return config


def main() -> None:
    """Run the Gmsh sizing comparison and save each result."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    settings = [("prism10", {}), ("gmsh10", {})]
    settings += [("gmsh10", {"chord_tolerance": sag}) for sag in (0.05, 0.02)]
    settings += [("gmsh10", {"points_per_circle": count}) for count in (12, 20)]
    cases = ["notch.step", "notch.iges", "rotated-notch.step", "rotated-notch.iges"]
    jobs = [
        (case, route, sizing, repeat)
        for repeat in range(1, 4)
        for case in cases
        for route, sizing in settings
    ]
    labels = [f"{case} {route} {sizing} #{repeat}" for case, route, sizing, repeat in jobs]
    result = {"configuration": configuration(), "bulk_size_mm": 4, "runs": []}
    with Job(parts=labels) as job:
        for label, (case, route, sizing, repeat) in zip(labels, jobs, strict=True):
            with job.part(label) as part:
                part.update(0, "Generate, verify and solve", repeat=repeat, force=True)
                start = perf_counter()
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row = pool.apply_async(worker, (case, route, sizing)).get(180)
                except Exception as exc:  # ruff: ignore[blind-except] - Archive every worker failure and continue the remaining cases.
                    row = {"status": "failed", "reason": repr(exc)}
                result["runs"].append(
                    dict(
                        case=case,
                        route=route,
                        **sizing,
                        repeat=repeat,
                        worker_wall_seconds=perf_counter() - start,
                        **row,
                    ),
                )
                output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
