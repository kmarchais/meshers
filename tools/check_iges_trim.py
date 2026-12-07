# Copyright (c) 2026 Kevin Marchais
"""Replay automatic trim selection on a reordered IGES group and an independent box."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from cad_iges_trim import faces, recover, signature
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.gp import gp_Trsf, gp_Vec
from OCP.IGESControl import IGESControl_Writer

CAD = Path(__file__).resolve().parents[1] / "benchmarks/cad"
PARAMETER_WIDTH = 64
VOLUME_TOL_MM3 = 1e-5


def _require(condition: bool, message: str) -> None:  # ruff: ignore[boolean-type-hint-positional-argument] - expression to validate.
    if not condition:
        raise AssertionError(message)


def reverse_group(source: Path, output: Path) -> None:
    """Reverse the IGES group members while preserving the parameter record layout."""
    lines = source.read_text(encoding="utf-8").splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("402,"))
    end = next(i for i in range(start, len(lines)) if ";" in lines[i][:PARAMETER_WIDTH])
    fields = (
        ""
        .join(line[:PARAMETER_WIDTH].strip() for line in lines[start : end + 1])
        .rstrip(";")
        .split(",")
    )
    _require(
        len(fields[2:]) == int(fields[1]),
        "IGES group count differs from the number of members",
    )
    payload = ",".join(fields[:2] + fields[2:][::-1]) + ";"
    for i in range(start, end + 1):
        split = (
            len(payload)
            if len(payload) <= PARAMETER_WIDTH
            else payload.rindex(",", 0, PARAMETER_WIDTH) + 1
        )
        lines[i] = payload[:split].ljust(PARAMETER_WIDTH) + lines[i][PARAMETER_WIDTH:]
        payload = payload[split:]
    _require(not payload, "Reversed group overflowed its parameter records")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _check_displaced_box(directory: Path, box: Path) -> str:
    original = faces(box)
    movable = max(original, key=lambda face: signature(face)[0])
    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(0.01, 0, 0))
    writer = IGESControl_Writer("MM", 0)
    for face in original:
        moved = (
            BRepBuilderAPI_Transform(face, shift, theCopyGeom=True).Shape()
            if face.IsSame(movable)
            else face
        )
        _require(writer.AddShape(moved), "Failed to transfer a displaced box face")
    gap = directory / "gap.iges"
    _require(writer.Write(str(gap)), "Failed to export the displaced box")
    rejected = directory / "rejected.iges"
    try:
        recover(gap, rejected)
    except ValueError as exc:
        reason = str(exc)
        _require(
            reason.startswith("0 valid single-face repairs"),
            "Unexpected displaced-box rejection",
        )
        _require(not rejected.exists(), "Rejected repair produced an output file")
    else:
        msg = "Recovered a physically displaced face"
        raise AssertionError(msg)
    return reason


def check(directory: Path) -> dict:
    """Return repair results for the original group, reversed group and box controls."""
    source = CAD / "partition/t20.iges"
    reordered = directory / "reordered.iges"
    reverse_group(source, reordered)
    out = directory / "solid.iges"
    base = recover(source, out)
    reverse = recover(reordered, out, reverse=True)
    label = base["replaced_label"]
    count = len(base["export_to_source"])
    _require(bool(label), "Expected a repaired label")
    _require(reverse["replaced_label"] == count + 1 - label, "Reordering changed the selected face")
    _require(
        abs(base["volume_mm3"] - reverse["volume_mm3"]) < VOLUME_TOL_MM3,
        "Reordering changed the repaired volume",
    )
    box = CAD / "fixtures/box.iges"
    intact = recover(box, out)
    _require(intact["free_edges"] == 0, "The intact box has free edges")
    _require(intact["replaced_label"] is None, "A face of the intact box was replaced")
    reason = _check_displaced_box(directory, box)
    return {
        "t20": base,
        "reversed_group": reverse,
        "box": intact,
        "displaced_box_rejection": reason,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        args.report.write_text(json.dumps(check(Path(temp)), indent=2) + "\n")
