# Copyright (c) 2026 Kevin Marchais

"""Time two orthogonal grid implementations with identical solver arrays."""

import argparse
import importlib.util
import json
import statistics
from collections.abc import Callable
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np
from pueue_progress import Job

from tools.cad_benchmark import CAD, _configuration, _digest  # ruff: ignore[import-private-name] - shared CAD inventory.

REPEATS = 9
Baseline = Callable[[Path, float, int], meshers.Mesh]


def _load_baseline(path: Path) -> Baseline:
    spec = importlib.util.spec_from_file_location("meshers._orthogonal_baseline", path)
    if spec is None or spec.loader is None:
        msg = "Expected a baseline Python implementation"
        raise ValueError(msg)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.mesh_orthogonal


def _compare(baseline: Baseline, path: Path, size: float) -> dict:
    def native() -> meshers.Mesh:
        mesh = meshers.generate_cad(path, method="orthogonal", size=size)
        if not isinstance(mesh, meshers.Mesh):
            msg = "Orthogonal meshing must return tetrahedra"
            raise TypeError(msg)
        return mesh

    before = baseline(path, size, 2_000_000)
    after = native()
    for name in ("points", "tetrahedra", "surface", "boundary_tags", "constraint_masks"):
        np.testing.assert_array_equal(getattr(before, name), getattr(after, name))
    np.testing.assert_allclose(
        [before.diagnostics[key] for key in ("volume", "minimum_mmg_quality")],
        [after.diagnostics[key] for key in ("volume", "minimum_mmg_quality")],
        rtol=1e-14,
    )
    runs: dict[str, list[dict]] = {"baseline": [], "optimized": []}
    for i in range(REPEATS):
        calls = (("baseline", lambda: baseline(path, size, 2_000_000)), ("optimized", native))
        for name, run in calls if i % 2 == 0 else calls[::-1]:
            start = perf_counter()
            mesh = run()
            elapsed = perf_counter() - start
            imported = mesh.diagnostics["cad_import_seconds"]
            runs[name].append({"seconds": elapsed, "cad_s": imported, "grid_s": elapsed - imported})
    return {
        "input": path.name,
        "sha256": _digest(path),
        "size_mm": size,
        "cells": len(after.tetrahedra),
        "array_equality": True,
        "medians": {
            name: {key: statistics.median(row[key] for row in rows) for key in rows[0]}
            for name, rows in runs.items()
        },
        "runs": runs,
    }


def main() -> None:
    """Compare the two implementations with reversed warm timing order."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    baseline = _load_baseline(args.baseline)
    fixture = CAD / "generalization"
    cases = [
        (path.with_suffix(ext), size)
        for path in (fixture / "sealed-housing", fixture / "orthogonal-holdout/rotated-stair")
        for ext in (".step", ".iges")
        for size in (1.5, 0.6)
    ]
    labels = [f"{path.name} at {size:g} mm" for path, size in cases]
    data = {
        "configuration": _configuration(),
        "baseline_sha256": _digest(args.baseline),
        "runs": [],
    }
    with Job(parts=labels) as job:
        for label, (path, size) in zip(labels, cases, strict=True):
            with job.part(label) as part:
                part.update(0, label, size=size, force=True)
                row = _compare(baseline, path, size)
                data["runs"].append(row)
                args.output.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
                part.update(1, "Verified identical mesh arrays", cells=row["cells"], force=True)
            job.result(label, cells=row["cells"], seconds=row["medians"]["optimized"]["seconds"])


if __name__ == "__main__":
    main()
