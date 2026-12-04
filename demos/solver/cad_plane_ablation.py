# Copyright (c) 2026 Kevin Marchais
"""Replay subsets of the four t20 plane moves with the cubic elasticity study."""

import argparse
import json
from collections.abc import Callable
from pathlib import Path
from time import perf_counter
from typing import Literal
from unittest.mock import patch

import numpy as np
from cad_cubic import CASE, evaluate
from cad_t20 import MeshArrays
from OCP.TopoDS import TopoDS_Shape, TopoDS_Solid
from OCP.TopTools import TopTools_IndexedMapOfShape
from pueue_progress import Job

from tools import cad_partition as partition
from tools.cad_benchmark import _configuration, _digest  # ruff: ignore[import-private-name] - Intercept the partition steps exercised by the cubic benchmark.
from tools.cad_fan_quality import factors


def _score(arrays: MeshArrays) -> np.ndarray:
    points, tetrahedra = arrays[:2]
    _, terms = factors(points[tetrahedra[:, 1:]], points[tetrahedra[:, 0]])
    quality = terms.prod(axis=1)
    return np.array([quality.min(), np.percentile(quality, 5)])


def selected_planes(
    grid_planes: Callable[..., np.ndarray],
    solid: TopoDS_Solid,
    box: np.ndarray,
    n: int,
    selection: int,
) -> tuple[np.ndarray, list[list[float]]]:
    """Return the grid after applying the selected shifts and a record of available moves."""
    grid = grid_planes(solid, box, n)
    shifted = grid_planes(solid, box, n, shift_trial=True)
    moves = []
    for bit, (i, axis) in enumerate(np.argwhere(grid != shifted)):
        moves.append([int(i), int(axis), grid[i, axis], shifted[i, axis]])
        if selection & (1 << bit):
            grid[i, axis] = shifted[i, axis]
    return grid, moves


def _record_worst_cell(
    arrays: MeshArrays,
    record: dict,
    faces: dict[tuple[int, ...], tuple[int, int]],
) -> None:
    xyz, cells, _, _ = arrays
    shell = xyz[cells[:, 1:]]
    h, terms = factors(shell, xyz[cells[:, 0]])
    quality = terms.prod(axis=1)
    k = quality.argmin()
    anchor, *tri = cells[k]
    grid = np.array(record["grid"])
    record.update(
        minimum=quality[k],
        p05=np.percentile(quality, 5),
        tet_index=int(k),
        piece=int(anchor - cells[:, 0].min() + 1),
        cell=[int(np.searchsorted(g, a) - 1) for g, a in zip(grid.T, xyz[anchor], strict=True)],
        partition_face_and_cad_tag=faces[tuple(sorted(tri))],
        anchor_mm=xyz[anchor].tolist(),
        triangle_mm=shell[k].tolist(),
        edges_mm=np.linalg.norm(shell[k] - np.roll(shell[k], 1, axis=0), axis=1).tolist(),
        height_mm=h[k],
        factors=terms[k].tolist(),
    )


def replay(
    case: str,
    divisions: int,
    mask: int | Literal["guard"],
    recovered: Path | None,
) -> dict[str, object]:
    """Return the cubic solve and worst fan cell for the selected plane moves."""
    record = {}
    selection = 0 if mask == "guard" else mask
    grid_planes = partition._grid_planes  # ruff: ignore[private-member-access] - Intercept the partition steps exercised by the cubic benchmark.
    tessellate = partition._tessellate  # ruff: ignore[private-member-access] - Intercept the partition steps exercised by the cubic benchmark.
    generate = partition._generate  # ruff: ignore[private-member-access] - Intercept the partition steps exercised by the cubic benchmark.
    faces = {}

    def planes(
        solid: TopoDS_Solid,
        box: np.ndarray,
        n: int,
        shift_trial: bool = False,  # ruff: ignore[boolean-default-value-positional-argument, boolean-type-hint-positional-argument] - Match the positional grid-plane callback used by the partitioner.
    ) -> np.ndarray:
        del shift_trial  # The replay mask selects the planes.
        grid, moves = selected_planes(grid_planes, solid, box, n, selection)
        record.update(moves=moves, grid=grid.tolist())
        return grid

    def triangles(
        shape: TopoDS_Shape,
        history: dict,
        deflection: float,
    ) -> tuple[TopTools_IndexedMapOfShape, list[np.ndarray], np.ndarray, np.ndarray]:
        ids, facets, tags, xyz = tessellate(shape, history, deflection)
        for i, (shell, tag) in enumerate(zip(facets, tags, strict=True)):
            for tri in shell:
                faces[tuple(sorted(tri))] = (i + 1, int(tag))
        return ids, facets, tags, xyz

    def mesh(
        path: Path,
        cad: dict,
        n: int,
        deflection: float,
        row: dict,
        **trials: bool | tuple[np.ndarray, np.ndarray] | None,
    ) -> MeshArrays:
        nonlocal selection
        reference = generate(path, cad, n, deflection, row, **trials)
        if mask == "guard" and record["moves"]:
            before = perf_counter()
            selection = 15
            reference_faces = faces.copy()
            reference_grid = record["grid"]
            candidate_row = {}
            candidate = generate(path, cad, n, deflection, candidate_row, **trials)
            old, new = _score(reference), _score(candidate)
            accepted = bool(np.all(new >= old))
            record["guard"] = {
                "accepted": accepted,
                "reference": old.tolist(),
                "candidate": new.tolist(),
                "seconds": perf_counter() - before,
            }
            if accepted:
                reference = candidate
                row.update(candidate_row)
            else:
                record["grid"] = reference_grid
                faces.clear()
                faces.update(reference_faces)
        _record_worst_cell(reference, record, faces)
        return reference

    started = perf_counter()
    with (
        patch.object(partition, "_grid_planes", planes),
        patch.object(partition, "_tessellate", triangles),
        patch("cad_cubic._generate", mesh),
    ):
        try:
            row = evaluate(case, "fan10", divisions, 0, recovered)
        except Exception as exc:  # ruff: ignore[blind-except] - Retain every failed benchmark case in the output.
            row = {"status": "failed", "error": str(exc)}
    return dict(
        case=case,
        divisions=divisions,
        mask=mask,
        **record,
        **row,
        elapsed_seconds=perf_counter() - started,
    )


def main() -> None:
    """Run the plane selections and write their mesh and solver measurements."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recovered", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--guard", action="store_true")
    args = parser.parse_args()
    settings = [(CASE, 5, i) for i in range(16)]
    settings += [
        (case, n, mask)
        for case, n in [("t20.iges", 5), ("tube.step", 4), ("tube.step", 5)]
        for mask in [0, 15]
    ]
    if args.guard:
        settings = [
            (case, n, "guard")
            for case, n in ((CASE, 5), ("t20.iges", 5), ("tube.step", 4), ("tube.step", 5))
        ]
    result = {
        "configuration": _configuration(),
        "recovered_sha256": _digest(args.recovered),
        "runs": [],
    }
    labels = [f"{c} grid {n} mask {m}" for c, n, m in settings]
    with Job(parts=labels) as job:
        for setting, label in zip(settings, labels, strict=True):
            with job.part(label) as part:
                part.update(0, "Split, localize, audit and solve", mask=setting[2], force=True)
                row = replay(*setting, args.recovered if setting[0] == "t20.iges" else None)
                result["runs"].append(row)
                args.output.write_text(
                    json.dumps(result, indent=2, default=lambda x: x.tolist()) + "\n",
                )
                part.update(1, row["status"], elapsed=row["elapsed_seconds"], force=True)


if __name__ == "__main__":
    main()
