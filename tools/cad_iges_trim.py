# Copyright (c) 2026 Kevin Marchais
"""Experimentally recover a single IGES trim by substituting a free-edge owner."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np
from meshers._cad_import import _read_shape, index_shapes  # ruff: ignore[import-private-name] - use the CAD importer and its face order.
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeVertex,
    BRepBuilderAPI_Sewing,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopoDS import TopoDS

if TYPE_CHECKING:
    from collections.abc import Iterable

    from OCP.TopoDS import TopoDS_Shape, TopoDS_Solid

CENTER_TOL_MM = 1e-4
AREA_TOL_MM2 = 1e-3


def faces(path: Path) -> list[TopoDS_Shape]:
    """Return all imported faces in exchange-file order."""
    return list(index_shapes(_read_shape(path), TopAbs_FACE))


def signature(face: TopoDS_Shape) -> np.ndarray:
    """Return the face center of mass and area."""
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, props, 1e-9)
    return np.array([*props.CentreOfMass().Coord(), props.Mass()])


def matches(row: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """Return the indices of face signatures within the center and area tolerances."""
    delta = rows - row
    return np.flatnonzero(
        (np.linalg.norm(delta[:, :3], axis=1) < CENTER_TOL_MM) & (abs(delta[:, 3]) < AREA_TOL_MM2),
    )


def sew(items: Iterable[TopoDS_Shape]) -> BRepBuilderAPI_Sewing:
    """Return the sewing operation, including its edge and face history."""
    sewing = BRepBuilderAPI_Sewing(1e-5)
    for face in items:
        sewing.Add(face)
    sewing.Perform()
    return sewing


def volume(solid: TopoDS_Shape) -> float:
    """Return the signed volume of a valid closed solid in cubic millimetres.

    Returns:
        Signed volume in cubic millimetres.

    Raises:
        ValueError: The solid is invalid or has nonpositive volume.
    """
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, props, Eps=1e-9, OnlyClosed=True)
    if not BRepCheck_Analyzer(solid).IsValid() or props.Mass() <= 0:
        msg = "Invalid solid or nonpositive volume"
        raise ValueError(msg)
    return props.Mass()


def closed(sewing: BRepBuilderAPI_Sewing, count: int) -> TopoDS_Solid | None:
    """Return the solid when sewing closes one shell and preserves the face count."""
    shape = sewing.SewedShape()
    shells = list(index_shapes(shape, TopAbs_SHELL))
    if sewing.NbFreeEdges() or sewing.NbMultipleEdges() or sewing.NbDeletedFaces():
        return None
    if (
        len(shells) != 1
        or not shells[0].Closed()
        or len(list(index_shapes(shells[0], TopAbs_FACE))) != count
    ):
        return None
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(shells[0])).Solid()
    if BRepCheck_Analyzer(solid).IsValid():
        return solid
    return None


def trim_distance(first: TopoDS_Shape, second: TopoDS_Shape) -> float:
    """Return the largest sampled distance from a trim edge to the other face's trims."""
    target = list(index_shapes(second, TopAbs_EDGE))
    largest = 0.0
    for edge in index_shapes(first, TopAbs_EDGE):
        curve = BRepAdaptor_Curve(TopoDS.Edge_s(edge))
        for t in np.linspace(curve.FirstParameter(), curve.LastParameter(), 33):
            vertex = BRepBuilderAPI_MakeVertex(curve.Value(t)).Vertex()
            largest = max(
                largest,
                min(BRepExtrema_DistShapeShape(vertex, e).Value() for e in target),
            )
    return largest


def _alternate_faces(source: Path, *, reverse: bool) -> list[TopoDS_Shape]:
    option = "read.surfacecurve.mode"
    previous = Interface_Static.IVal_s(option)
    try:
        if not Interface_Static.SetIVal_s(option, 3):
            msg = "OCCT model-space mode unavailable"
            raise ValueError(msg)
        alternate = faces(source)
    finally:
        Interface_Static.SetIVal_s(option, previous)
    if reverse:
        alternate.reverse()
    return alternate


def _repair(
    alternate: list[TopoDS_Shape],
    original: list[TopoDS_Shape],
    owners: list[int],
    signatures: np.ndarray,
    *,
    free_count: int,
) -> tuple[int, TopoDS_Shape, TopoDS_Solid]:
    rows = np.array([signature(f) for f in alternate])
    candidates = []
    for i in owners:
        ids = matches(signatures[i], rows)
        if len(ids) != 1 or len(matches(rows[ids[0]], signatures)) != 1:
            continue
        donor = alternate[ids[0]]
        trial = sew(donor if j == i else face for j, face in enumerate(original))
        result = closed(trial, len(original))
        if result is not None:
            candidates.append((i, donor, result))
    if len(candidates) != 1:
        msg = f"{len(candidates)} valid single-face repairs for {free_count} free edges"
        raise ValueError(msg)
    return candidates[0]


def _export(output: Path, solid: TopoDS_Solid, signatures: np.ndarray, report: dict) -> None:
    report["volume_mm3"] = volume(solid)
    with TemporaryDirectory(dir=output.parent) as temp:
        path = Path(temp) / "solid.iges"
        writer = IGESControl_Writer("MM", 1)
        if not writer.AddShape(solid) or not writer.Write(str(path)):
            msg = "IGES export failed"
            raise ValueError(msg)
        shape = _read_shape(path)
        (imported,) = index_shapes(shape, TopAbs_SOLID)
        report["reimport_volume_mm3"] = volume(imported)
        if not np.isclose(report["volume_mm3"], report["reimport_volume_mm3"], rtol=1e-8, atol=0):
            msg = "Volume changed during IGES round trip"
            raise ValueError(msg)
        labels = []
        for face in index_shapes(shape, TopAbs_FACE):
            ids = matches(signature(face), signatures)
            if len(ids) != 1:
                msg = "Ambiguous exported label"
                raise ValueError(msg)
            labels.append(int(ids[0]) + 1)
        if sorted(labels) != list(range(1, len(signatures) + 1)):
            msg = "Lost exported labels"
            raise ValueError(msg)
        report["export_to_source"] = labels
        path.replace(output)


def recover(source: Path, output: Path, *, reverse: bool = False) -> dict:
    """Return repair and round-trip measurements after writing the verified IGES solid.

    Returns:
        Face labels, volume checks and recovery time.

    Raises:
        ValueError: The input, repair or exported solid fails validation.
    """
    if source.suffix.lower() not in {".igs", ".iges"} or source.resolve() == output.resolve():
        msg = "Supply an IGES input and a separate output"
        raise ValueError(msg)
    start = perf_counter()
    original = faces(source)
    signatures = np.array([signature(f) for f in original])
    initial = sew(original)
    free = [initial.FreeEdge(j + 1) for j in range(initial.NbFreeEdges())]
    owners = []
    for i, face in enumerate(original):
        sewn = initial.Modified(face) if initial.IsModified(face) else face
        if any(e.IsSame(f) for e in index_shapes(sewn, TopAbs_EDGE) for f in free):
            owners.append(i)
    solid = closed(initial, len(original))
    report = {
        "free_edges": len(free),
        "owner_labels": [i + 1 for i in owners],
        "replaced_label": None,
    }
    if solid is None:
        i, donor, solid = _repair(
            _alternate_faces(source, reverse=reverse),
            original,
            owners,
            signatures,
            free_count=len(free),
        )
        report.update(
            replaced_label=i + 1,
            trim_samples_per_edge=33,
            original_to_donor_mm=trim_distance(original[i], donor),
            donor_to_original_mm=trim_distance(donor, original[i]),
        )
    _export(output, solid, signatures, report)
    report["recovery_seconds_including_validation"] = perf_counter() - start
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(recover(args.input, args.output), indent=2))  # ruff: ignore[print] - CLI result.
