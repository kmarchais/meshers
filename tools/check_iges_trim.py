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


def reverse_group(source, output):
    lines = source.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("402,"))
    end = next(i for i in range(start, len(lines)) if ";" in lines[i][:64])
    fields = "".join(line[:64].strip() for line in lines[start : end + 1]).rstrip(";").split(",")
    assert len(fields[2:]) == int(fields[1])
    payload = ",".join(fields[:2] + fields[2:][::-1]) + ";"
    for i in range(start, end + 1):
        split = len(payload) if len(payload) <= 64 else payload.rindex(",", 0, 64) + 1
        lines[i] = payload[:split].ljust(64) + lines[i][64:]
        payload = payload[split:]
    assert not payload
    output.write_text("\n".join(lines) + "\n")


def check(directory):
    source = CAD / "partition/t20.iges"
    reordered = directory / "reordered.iges"
    reverse_group(source, reordered)
    out = directory / "solid.iges"
    base = recover(source, out)
    reverse = recover(reordered, out, reverse=True)
    label = base["replaced_label"]
    count = len(base["export_to_source"])
    assert label and reverse["replaced_label"] == count + 1 - label
    assert abs(base["volume_mm3"] - reverse["volume_mm3"]) < 1e-5
    box = CAD / "fixtures/box.iges"
    intact = recover(box, out)
    assert intact["free_edges"] == 0 and intact["replaced_label"] is None
    original = faces(box)
    movable = max(original, key=lambda face: signature(face)[0])
    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(0.01, 0, 0))
    writer = IGESControl_Writer("MM", 0)
    for face in original:
        if face.IsSame(movable):
            face = BRepBuilderAPI_Transform(face, shift, True).Shape()
        assert writer.AddShape(face)
    gap = directory / "gap.iges"
    assert writer.Write(str(gap))
    rejected = directory / "rejected.iges"
    try:
        recover(gap, rejected)
    except ValueError as exc:
        reason = str(exc)
        assert reason.startswith("0 valid single-face repairs") and not rejected.exists()
    else:
        raise AssertionError("Recovered a physically displaced face")
    return dict(t20=base, reversed_group=reverse, box=intact, displaced_box_rejection=reason)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        args.report.write_text(json.dumps(check(Path(temp)), indent=2) + "\n")
