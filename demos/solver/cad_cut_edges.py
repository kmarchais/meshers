"""Measure exact split-edge lengths before tessellation and score the resulting fans."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

import numpy as np
from cad_plane_ablation import CASE, selected_planes
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.GProp import GProp_GProps
from OCP.gp import gp_Pnt
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from pueue_progress import Job

from tools import cad_partition as cad
from tools.cad_fan_quality import factors


def run(path, inspected, n, mask, inject_crossing):
    row = {}
    grid_planes, split = cad._grid_planes, cad._split

    def planes(solid, box, divisions, trial):
        grid, moves = selected_planes(grid_planes, solid, box, divisions, mask)
        row["moves"] = moves
        return grid

    def measure(solid, faces, box, grid):
        actual = grid.copy()
        if inject_crossing:
            actual[1, 0] += 6e-6
        shape, history = split(solid, faces, box, actual)
        internal_edges = {
            edge
            for face in cad.index_shapes(shape, cad.TopAbs_FACE)
            if face not in history
            for edge in cad.index_shapes(face, cad.TopAbs_EDGE)
        }
        props = GProp_GProps()
        lengths = []
        for edge in internal_edges:
            BRepGProp.LinearProperties_s(edge, props)
            if props.Mass() > 0:
                lengths.append(props.Mass())
        row.update(
            cut_edges=len(lengths), shortest_mm=min(lengths), p05_mm=np.percentile(lengths, 5)
        )
        row["predict_seconds"] = perf_counter() - start
        return shape, history

    diagnostics = {}
    with patch.object(cad, "_grid_planes", planes), patch.object(cad, "_split", measure):
        start = perf_counter()
        try:
            xyz, cells, _, _ = cad._generate(
                path, inspected, n, inspected["max_extent_mm"] / 500, diagnostics
            )
        except ValueError as exc:
            row["failure"] = str(exc)
        else:
            _, terms = factors(xyz[cells[:, 1:]], xyz[cells[:, 0]])
            quality = terms.prod(axis=1)
            row.update(
                minimum=quality.min(),
                p05=np.percentile(quality, 5),
                cooccupied_pairs=len(diagnostics["cooccupied_cell_pairs"]),
            )
    return dict(mask=mask, seconds=perf_counter() - start, **row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recovered", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    settings = [(CASE, 5, range(16)), ("recovered", 5, [0, -1])]
    settings += [
        (case, n, [0, -1])
        for case in ("tube.step", "tilted-offset-tube.step", "notch.step", "slot", "crossing")
        for n in (4, 5)
    ]
    result = dict(configuration=cad._configuration(), runs=[])
    with (
        TemporaryDirectory() as folder,
        Job(parts=[f"{c} {n} {m}" for c, n, masks in settings for m in masks]) as job,
    ):
        slot = Path(folder) / "slot.step"
        writer = STEPControl_Writer()
        block = BRepPrimAPI_MakeBox(20, 10, 5).Shape()
        cutter = BRepPrimAPI_MakeBox(gp_Pnt(9, 4, -1), 2, 7, 7).Shape()
        assert (
            writer.Transfer(BRepAlgoAPI_Cut(block, cutter).Shape(), STEPControl_AsIs)
            == IFSelect_RetDone
        )
        assert writer.Write(str(slot)) == IFSelect_RetDone
        paths = {
            CASE: cad._wheel_files()[0][CASE],
            "recovered": args.recovered,
            "slot": slot,
            "crossing": cad.FIXTURES / "box.step",
        }
        for case, n, masks in settings:
            path = paths.get(case, cad.FIXTURES / case)
            inspected = cad._inspect(path)
            for mask in masks:
                with job.part(f"{case} {n} {mask}") as part:
                    part.update(
                        0,
                        "Split, measure edges and generate fan",
                        divisions=n,
                        mask=mask,
                        force=True,
                    )
                    row = run(path, inspected, n, mask, case == "crossing")
                    result["runs"].append(
                        dict(case=case, divisions=n, sha256=cad._digest(path), **row)
                    )
                    args.output.write_text(json.dumps(result, indent=2) + "\n")
                    part.update(
                        1, row.get("failure", "Fan measured"), seconds=row["seconds"], force=True
                    )


if __name__ == "__main__":
    main()
