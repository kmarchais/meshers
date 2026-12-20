# Copyright (c) 2026 Kevin Marchais

"""Make a local Tet4 repair exercise or grade an exported candidate."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from meshers import Mesh, generate, generate_cad
from meshers.agent import Session, bundle

TARGET = 0.35
GRID = 8
PLATE = Path(__file__).resolve().parents[2] / "benchmarks" / "cad" / "fixtures" / "plate.step"


def _plate() -> dict:
    # Pick the two cells near the upper rim of the bore and one ring of face neighbors.
    mesh = generate_cad(PLATE, size=1.5, order=1)
    if not isinstance(mesh, Mesh):
        msg = "The plate exercise requires Tet4 cells"
        raise TypeError(msg)
    data = bundle(mesh, "mm")
    region = {"bounds": [[3.5, 1.1, 3.3], [3.8, 1.22, 3.34]], "rings": 1}
    report = Session(data).call("inspect", region=region)
    data["selection"] = [i for i, _ in report["connectivity"]]
    if not data["selection"] or len(data["selection"]) != report["quality"]["selected"]:
        msg = "Plate pick is empty or exceeds the inspection page"
        raise ValueError(msg)
    return data


def exercise(case: str) -> dict:
    """Pick a patch on an existing STEP mesh or distort two sets of interior cube nodes.

    Returns:
        An input bundle without the original coordinates or a proposed repair.
    """
    if case == "plate":
        return _plate()
    mesh = generate(lambda x, _y, _z: x * 0 - 1, cells=GRID, optimize_passes=0, threads=1)
    points = mesh.points.copy()
    x, y, z = points.T
    sites = [0.25, 0.5, 0.75] if case == "batch" else [0.5]
    plane = np.isin(y, sites) & np.isin(z, sites)
    left = np.flatnonzero(plane & np.isclose(x, 0.25))
    right = np.flatnonzero(plane & np.isclose(x, 0.75))
    # Stop just short of the axial neighbor. Collapsing the edge would make
    # the fixture inadmissible before the agent could inspect it.
    if case != "clean":
        points[left, 0] += 0.96 / GRID
    points[right, 0] -= 0.96 / GRID
    picked = np.isin(mesh.tetrahedra, left).any(axis=1)
    data = bundle(mesh, "mm")
    data["points"] = points.tolist()
    data["selection"] = np.flatnonzero(picked).tolist()
    if case == "locked":
        data["locked"] = left.tolist()
    return data


def _cells(model: dict) -> dict[int, list[int]]:
    return dict(zip(model["cell_ids"], model["cells"], strict=True))


def verify(original: dict, candidate: dict) -> dict:
    """Grade a fixed-count edit by solver ID, independently of the returned selection.

    Returns:
        Number of moves, affected cells and minimum gamma in the picked cells.

    Raises:
        ValueError: The edit missed the target or changed anything outside its scope.
    """
    source = Session(original)
    before = source.call("snapshot")
    session = Session(candidate)
    after = session.call("snapshot")
    initial = source.call("evaluate", metric="gamma", region={"picked": True})["min"]
    # In the locked fixture the only interior node in the pick is protected.
    if before["locked"] or initial >= TARGET:
        if before != after:
            msg = "This exercise requires leaving the original revision unchanged"
            raise ValueError(msg)
        return {"unchanged": True, "gamma_min": initial}
    for key in before.keys() - {"points", "cells", "cell_ids", "revision", "selection"}:
        if before[key] != after[key]:
            msg = f"Unexpected change to {key}"
            raise ValueError(msg)
    moved = np.any(np.asarray(before["points"]) != after["points"], axis=1)
    old, new = _cells(before), _cells(after)
    outside = old.keys() - set(before["selection"])
    touched = {i for i, tet in old.items() if new.get(i) != tet or moved[tet].any()}
    protected = before["locked"] + np.ravel(before["faces"]).tolist()
    if moved[protected].any() or touched & outside:
        msg = "Moved a protected node or changed an unselected cell"
        raise ValueError(msg)
    report = session.call("evaluate", metric="gamma", region={"ids": sorted(new.keys() - outside)})
    if report["min"] is None or report["min"] < TARGET:
        msg = "Picked cells still miss the gamma target"
        raise ValueError(msg)
    return {"moved": int(moved.sum()), "touched": len(touched), "gamma_min": report["min"]}


def main() -> None:
    """Write a fresh exercise or check a saved solution against it."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--case",
        choices=["single", "batch", "locked", "clean", "plate"],
        default="single",
    )
    mode.add_argument("--check", type=Path, metavar="SOLUTION")
    args = parser.parse_args()
    if args.check:
        result = verify(
            json.loads(args.fixture.read_text(encoding="utf-8")),
            json.loads(args.check.read_text(encoding="utf-8")),
        )
        sys.stdout.write(json.dumps(result) + "\n")
    else:
        data = exercise(args.case)
        with args.fixture.open("x", encoding="utf-8") as file:
            json.dump(data, file, allow_nan=False)


if __name__ == "__main__":
    main()
