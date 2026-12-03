# Copyright (c) 2026 Kevin Marchais
"""Measure exterior triangle shape and bending error on quadratic notch meshes."""

from __future__ import annotations

import argparse
import importlib
import itertools
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolated solver workers.
import sys
import tempfile
from pathlib import Path
from time import monotonic
from typing import TYPE_CHECKING

import cad_notch_bending_stress as bending
import numpy as np
from pueue_progress import Job

if TYPE_CHECKING:
    from numpy.typing import NDArray

ARCHIVE = Path("benchmarks/cad/partition/2026-12-01-notch-bending-stress.json")
SETTINGS = [
    ("prism", 2, 3),
    ("graded-prism", 2, None),
    ("graded-prism", 2, 0.06),
    ("gmsh-local", 2, 0.65),
    ("gmsh-field", 2, 0.65),
    ("gmsh", 1.1, 0),
]
SUBTRIANGLES = [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]]


def triangle_quality(points: NDArray) -> NDArray:
    """Return normalized MMG shape scores for triangles in three dimensions."""
    edges = np.roll(points, -1, axis=-2) - points
    twice_area = np.linalg.norm(np.cross(edges[..., 0, :], edges[..., 1, :]), axis=-1)
    return 2 * np.sqrt(3) * twice_area / np.sum(edges**2, axis=(-2, -1))


def _quantiles(values: NDArray) -> dict[str, float]:
    return dict(zip(("min", "p05", "median"), np.quantile(values, [0, 0.05, 0.5]), strict=True))


def solve(  # ruff: ignore[too-many-arguments, too-many-positional-arguments] - bending solver callback.
    xyz: NDArray,
    cells: NDArray,
    faces: NDArray,
    tags: NDArray,
    supports: list,
    generation: float,
    bounds: dict | None,
) -> dict:
    """Return bending results and shape distributions for the solver-read mesh."""
    solver = bending.stress.solve_mesh if bounds is None else bending.solve
    row = solver(xyz, cells, faces, tags, supports, generation, bounds)
    q = triangle_quality(xyz[faces[:, :3]])
    corners = xyz[cells[:, :4]]
    edges = bending.stress.tet.TET_EDGES
    lengths_squared = np.sum((corners[:, edges[:, 0]] - corners[:, edges[:, 1]]) ** 2, axis=(1, 2))
    det = np.linalg.det(corners[:, 1:] - corners[:, :1])
    row.update(
        faces=len(faces),
        triangle=_quantiles(q),
        tri6_subtriangles=_quantiles(triangle_quality(xyz[faces[:, SUBTRIANGLES]])),
        tetrahedron=_quantiles(12 * np.sqrt(3) * det / lengths_squared**1.5),
        face_tags={
            int(t): dict(count=int(np.count_nonzero(tags == t)), **_quantiles(q[tags == t]))
            for t in np.unique(tags)
        },
    )
    return row


def main() -> None:
    """Run the release screen or repeat frozen settings on each orientation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", nargs=3)
    phase = parser.add_mutually_exclusive_group()
    phase.add_argument("--screen", action="store_true")
    phase.add_argument("--bore", action="store_true")
    parser.add_argument("--settings", type=int, nargs="+")
    args = parser.parse_args()
    settings = (
        [("graded-prism", 2, sag) for sag in (None, 0.0125, 0.018, 0.022, 0.03, 0.04, 0.06, 0.1)]
        if args.screen
        else SETTINGS
    )
    reference = bending.transfer.BORE_REFERENCE if args.bore else ARCHIVE
    archive = json.loads(reference.read_text(encoding="utf-8"))
    if args.case:
        shape, ext, index = args.case
        # Both bindings are loaded before timing import, generation and array extraction.
        for module in ("gmsh", "meshers._cad_profile"):
            importlib.import_module(module)
        row = bending.transfer.measure(
            shape,
            ext,
            int(index),
            args.holdout,
            settings=settings,
            solve=solve,
            extent_mm=3,
        )
        if args.bore:
            bending.stress._assess(row, archive["reference"])  # ruff: ignore[private-member-access] - same bore reference and acceptance limits.
            row["accepted"] = row["status"] == "accepted"
        else:
            bending.assess(row, archive["curved_reference"])
        args.output.write_text(json.dumps(row), encoding="utf-8")
        return
    config = bending.transfer.cad._configuration()  # ruff: ignore[private-member-access] - shared CAD snapshot.
    config["thread_environment"] = {name: os.getenv(name) for name in config["thread_environment"]}
    config["gmsh_options"] = archive["configuration"]["gmsh_options"]
    for field in ("gmsh_algorithm_3d", "gmsh_sweep"):
        config.pop(field)
    data = {
        "settings": settings,
        "gmsh_local_transition_mm": 3,
        "configuration": config,
        "reference": str(
            reference.relative_to(Path.cwd()) if reference.is_absolute() else reference,
        ),
        "runs": [],
    }
    indices = args.settings or list(range(len(settings)))
    shapes = ("bore",) if args.bore else ("release", "holdout", "original")
    cases = [
        (shape, ext, indices[(i + repeat) % len(indices)], repeat + 1)
        for repeat, shape, ext, i in itertools.product(
            range(1 if args.screen else 3),
            ("release",) if args.screen else shapes,
            ("step", "iges"),
            range(len(indices)),
        )
    ]
    start = monotonic()
    with tempfile.TemporaryDirectory() as folder, Job() as job:
        worker = Path(folder) / "worker.json"
        for k, (shape, ext, i, repeat) in enumerate(cases):
            job.update(
                k / len(cases),
                f"{shape} {ext} {settings[i][0]}",
                eta_s=(monotonic() - start) * (len(cases) - k) / max(1, k),
                worker=k + 1,
                repeat=repeat,
                force=True,
            )
            try:
                subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed local worker.
                    [
                        sys.executable,
                        __file__,
                        args.holdout,
                        worker,
                        *(["--screen"] if args.screen else []),
                        *(["--bore"] if args.bore else []),
                        "--case",
                        shape,
                        ext,
                        str(i),
                    ],
                    check=True,
                    capture_output=True,
                    timeout=90,
                )
                row = json.loads(worker.read_text(encoding="utf-8"))
            except subprocess.CalledProcessError as error:
                row = {"error": error.stderr.decode(errors="replace").strip().splitlines()[-1:]}
            except subprocess.TimeoutExpired:
                row = {"error": "worker timeout"}
            data["runs"].append(dict(shape=shape, format=ext, setting=i, repeat=repeat, **row))
            args.output.write_text(json.dumps(data, separators=(",", ":")) + "\n", encoding="utf-8")
        job.update(1, "Finished notch comparisons", workers=len(cases), force=True)


if __name__ == "__main__":
    main()
