# Copyright (c) 2026 Kevin Marchais
"""Record the 4 mm prism subdivision trace alongside the cubic elasticity audit."""

import argparse
import json
from pathlib import Path

import numpy as np
from cad_cubic import evaluate, signatures
from meshers import _cad_profile as profile  # ruff: ignore[import-private-name] - Trace the selected caps and wall subdivision in the release prism mesher.
from OCP.BRep import BRep_Tool
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from pueue_progress import Job

from demos.solver.solver_checks import require
from tools.cad_benchmark import FIXTURES, _configuration  # ruff: ignore[import-private-name] - Trace the selected caps and wall subdivision in the release prism mesher.


def _trace(path: Path) -> dict:
    """Read the selected caps and compare each face to its STEP counterpart.

    Returns:
        Cap tags, sweep, face differences and the wall subdivision counts.
    """
    _, faces = profile.read_solid(path)
    _, walls, sweep, caps = profile._prism(faces)  # ruff: ignore[private-member-access] - Trace the selected caps and wall subdivision in the release prism mesher.
    boundary = profile.read_profile(path, 4, 100000)[-2]
    delta = signatures(path) - signatures(path.with_suffix(".step"))
    return {
        "cap_tags": caps,
        "sweep_mm": sweep.Coord(),
        "height_mm": sweep.Magnitude(),
        "max_same_tag_centroid_delta_mm": float(np.linalg.norm(delta[:, :3], axis=1).max()),
        "max_same_tag_area_delta_mm2": float(abs(delta[:, 3]).max()),
        "max_edge_tolerance_mm": max(
            BRep_Tool.Tolerance_s(TopoDS.Edge_s(edge))
            for face in faces
            for edge in profile.index_shapes(face, TopAbs_EDGE)
        ),
        "walls": [
            {
                "tag": tag,
                "segments": boundary.count(tag),
                "length_mm": profile.GCPnts_AbscissaPoint.Length_s(profile.BRepAdaptor_Curve(edge)),
            }
            for edge, _, tag in walls
        ],
    }


def _measure(case: str, row: dict) -> None:
    row.update(_trace(FIXTURES / case))
    row.update(evaluate(case, "prism10", 0, 0, frame_study=True, size_mm=4))
    row["cap_triangles"] = row["verified_faces_per_tag"][row["cap_tags"][0]]
    row["axial_layers"], remainder = divmod(
        row["tetrahedra"],
        3 * row["cap_triangles"],
    )
    require(remainder == 0, "Incomplete prism layer")


def main() -> None:
    """Run each format through the cubic solver and retain failed cases."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases = [
        f"{solid}.{ext}"
        for solid in ("notch", "rotated-notch", "plate")
        for ext in ("step", "iges")
    ]
    result = {"configuration": _configuration(), "runs": []}
    with Job(parts=cases) as job:
        for case in cases:
            with job.part(case) as part:
                part.update(0, "Inspect, generate and solve", size_mm=4, force=True)
                row = {"case": case}
                try:
                    _measure(case, row)
                except Exception as exc:  # ruff: ignore[blind-except] - Retain every failed benchmark case in the output.
                    row.update(status="failed", reason=repr(exc))
                result["runs"].append(row)
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(case, complete=int(row["status"] != "failed"))


if __name__ == "__main__":
    main()
