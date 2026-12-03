# Copyright (c) 2026 Kevin Marchais
"""Measure exterior triangle shape and bending error on CAD prism meshes."""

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

from benchmarks.cad.metrics import triangle_quality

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
# Recorded workers refer to these settings by index. The third value is wall size
# for local Gmsh, chord sag for graded and lattice prisms, or layers for prism.
TET4_SETTINGS = [
    ("prism", 2, 3),
    ("graded-prism", 2, 0.06),
    ("gmsh-field", 2, 0.65),
    ("graded-prism", 0.8, 0.006),
    ("graded-prism", 0.55, 0.006),
    ("graded-prism", 0.4, 0.006),
    ("gmsh-field", 0.8, 0.24),
    ("gmsh-field", 0.55, 0.24),
    ("gmsh-field", 0.4, 0.24),
    ("gmsh", 0.32, 0),
    ("gmsh-field-hxt", 0.55, 0.24),
    ("graded-prism", 0.42, 0.003),
    ("graded-prism", 0.4, 0.003),
    ("graded-prism", 0.38, 0.003),
    ("gmsh-field", 0.32, 0.19),
    ("gmsh-field-hxt", 0.32, 0.19),
    ("gmsh-hxt", 0.28, 0),
    ("lattice-prism", 0.41, 0.008),
    ("gmsh", 0.28, 0),
    ("lattice-prism", 0.36, 0.004),
    ("gmsh-field-hxt", 0.30, 0.18),
    ("gmsh-field-hxt", 0.32, 0.16),
    ("gmsh-field", 0.30, 0.18),
    ("gmsh-hxt", 0.24, 0),
    ("lattice-prism", 0.34, 0.003),
    ("lattice-prism", 0.32, 0.003),
    ("lattice-prism", 0.36, 0.003),
    ("lattice-prism", 0.35, 0.0025),
    ("lattice-prism", 0.30, 0.0045),
    ("lattice-prism", 1 / 3, 0.008),
    ("lattice-prism", 0.36, 0.008),
    ("lattice-prism", 0.35, 0.006),
    ("lattice-prism", 0.38, 0.0045),
    ("lattice-prism", 0.39, 0.0045),
    ("lattice-prism", 0.35, 0.0045),
    ("lattice-prism", 0.34, 0.0045),
    ("lattice-prism", 0.32, 0.006),
    ("gmsh-field-hxt", 0.31, 0.19),
    ("gmsh-field-hxt", 0.30, 0.20),
    ("gmsh-hxt", 0.22, 0),
    ("lattice-prism", 0.275, 0.0045),
    ("lattice-prism", 0.28, 0.0045),
    ("gmsh-hxt", 0.31, 0),
]
SUBTRIANGLES = [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]]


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
        tetrahedron=_quantiles(12 * np.sqrt(3) * det / lengths_squared**1.5),
        face_tags={
            int(t): dict(count=int(np.count_nonzero(tags == t)), **_quantiles(q[tags == t]))
            for t in np.unique(tags)
        },
    )
    if faces.shape[1] == bending.stress.tet.TRI_NODES:
        row["tri6_subtriangles"] = _quantiles(triangle_quality(xyz[faces[:, SUBTRIANGLES]]))
    return row


def _configuration(archive: dict, *, tet4: bool) -> dict:
    config = bending.transfer.cad._configuration()  # ruff: ignore[private-member-access] - shared CAD snapshot.
    config["thread_environment"] = {name: os.getenv(name) for name in config["thread_environment"]}
    config["gmsh_options"] = archive["configuration"]["gmsh_options"]
    for field in ("gmsh_algorithm_3d", "gmsh_sweep"):
        config.pop(field)
    if tet4:
        config["gmsh_options"] = {**config["gmsh_options"], "Mesh.ElementOrder": 1}
        config["gmsh_options"].pop("Mesh.Algorithm3D")
        config["gmsh_algorithm_3d_by_route"] = {
            "gmsh": 1,
            "gmsh-field": 1,
            "gmsh-hxt": 10,
            "gmsh-field-hxt": 10,
        }
    return config


def _arguments() -> tuple[argparse.Namespace, list]:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", nargs=3)
    phase = parser.add_mutually_exclusive_group()
    phase.add_argument("--screen", action="store_true")
    phase.add_argument("--bore", action="store_true")
    phase.add_argument("--tet4", action="store_true")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--shapes", nargs="+", choices=("release", "original", "holdout"))
    parser.add_argument("--formats", nargs="+", choices=("step", "iges"))
    parser.add_argument("--settings", type=int, nargs="+")
    args = parser.parse_args()
    settings = (
        [("graded-prism", 2, sag) for sag in (None, 0.0125, 0.018, 0.022, 0.03, 0.04, 0.06, 0.1)]
        if args.screen
        else SETTINGS
    )
    if args.tet4:
        settings = TET4_SETTINGS
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    if args.settings and any(i < 0 or i >= len(settings) for i in args.settings):
        parser.error("--settings must index the selected settings table")
    return args, settings


def main() -> None:
    """Run the release screen or repeat frozen settings on each orientation."""
    args, settings = _arguments()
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
            order=1 if args.tet4 else 2,
        )
        if args.bore:
            bending.stress._assess(row, archive["reference"])  # ruff: ignore[private-member-access] - same bore reference and acceptance limits.
            row["accepted"] = row["status"] == "accepted"
        else:
            bending.assess(row, archive["curved_reference"])
        args.output.write_text(json.dumps(row), encoding="utf-8")
        return
    data = {
        "order": 1 if args.tet4 else 2,
        "settings": settings,
        "gmsh_local_transition_mm": 3,
        "configuration": _configuration(archive, tet4=args.tet4),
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
            range(1 if args.screen else args.repeats),
            ("release",) if args.screen else (args.shapes or shapes),
            args.formats or ("step", "iges"),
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
                        *(["--tet4"] if args.tet4 else []),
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
