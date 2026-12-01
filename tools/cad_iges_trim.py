# Copyright (c) 2026 Kevin Marchais
"""Experimentally recover a single IGES trim by substituting a free-edge owner."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from meshers._cad_import import _read_shape, index_shapes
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


def faces(path):
    return list(index_shapes(_read_shape(path), TopAbs_FACE))


def signature(face):
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, props, 1e-9)
    return np.array([*props.CentreOfMass().Coord(), props.Mass()])


def matches(row, rows):
    delta = rows - row
    return np.flatnonzero((np.linalg.norm(delta[:, :3], axis=1) < 1e-4) & (abs(delta[:, 3]) < 1e-3))


def sew(items):
    sewing = BRepBuilderAPI_Sewing(1e-5)
    for face in items:
        sewing.Add(face)
    sewing.Perform()
    return sewing


def volume(solid):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, props, 1e-9, True)
    if not BRepCheck_Analyzer(solid).IsValid() or props.Mass() <= 0:
        raise ValueError("Invalid solid or nonpositive volume")
    return props.Mass()


def closed(sewing, count):
    shape = sewing.SewedShape()
    shells = list(index_shapes(shape, TopAbs_SHELL))
    if (
        sewing.NbFreeEdges()
        or sewing.NbMultipleEdges()
        or sewing.NbDeletedFaces()
        or len(shells) != 1
        or not shells[0].Closed()
        or len(list(index_shapes(shells[0], TopAbs_FACE))) != count
    ):
        return None
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(shells[0])).Solid()
    if BRepCheck_Analyzer(solid).IsValid():
        return solid
    return None


def trim_distance(first, second):
    target = list(index_shapes(second, TopAbs_EDGE))
    largest = 0.0
    for edge in index_shapes(first, TopAbs_EDGE):
        curve = BRepAdaptor_Curve(TopoDS.Edge_s(edge))
        for t in np.linspace(curve.FirstParameter(), curve.LastParameter(), 33):
            vertex = BRepBuilderAPI_MakeVertex(curve.Value(t)).Vertex()
            largest = max(
                largest, min(BRepExtrema_DistShapeShape(vertex, e).Value() for e in target)
            )
    return largest


def recover(source, output, reverse=False):
    if source.suffix.lower() not in {".igs", ".iges"} or source.resolve() == output.resolve():
        raise ValueError("Supply an IGES input and a separate output")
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
    report = dict(free_edges=len(free), owner_labels=[i + 1 for i in owners], replaced_label=None)
    if solid is None:
        option = "read.surfacecurve.mode"
        previous = Interface_Static.IVal_s(option)
        try:
            if not Interface_Static.SetIVal_s(option, 3):
                raise ValueError("OCCT model-space mode unavailable")
            alternate = faces(source)
        finally:
            Interface_Static.SetIVal_s(option, previous)
        if reverse:
            alternate.reverse()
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
            raise ValueError(
                f"{len(candidates)} valid single-face repairs for {len(free)} free edges"
            )
        i, donor, solid = candidates[0]
        report.update(
            replaced_label=i + 1,
            trim_samples_per_edge=33,
            original_to_donor_mm=trim_distance(original[i], donor),
            donor_to_original_mm=trim_distance(donor, original[i]),
        )
    report["volume_mm3"] = volume(solid)
    with TemporaryDirectory(dir=output.parent) as temp:
        path = Path(temp) / "solid.iges"
        writer = IGESControl_Writer("MM", 1)
        if not writer.AddShape(solid) or not writer.Write(str(path)):
            raise ValueError("IGES export failed")
        shape = _read_shape(path)
        (imported,) = index_shapes(shape, TopAbs_SOLID)
        report["reimport_volume_mm3"] = volume(imported)
        if not np.isclose(report["volume_mm3"], report["reimport_volume_mm3"], rtol=1e-8, atol=0):
            raise ValueError("Volume changed during IGES round trip")
        labels = []
        for face in index_shapes(shape, TopAbs_FACE):
            ids = matches(signature(face), signatures)
            if len(ids) != 1:
                raise ValueError("Ambiguous exported label")
            labels.append(int(ids[0]) + 1)
        if sorted(labels) != list(range(1, len(original) + 1)):
            raise ValueError("Lost exported labels")
        report["export_to_source"] = labels
        path.replace(output)
    report["recovery_seconds_including_validation"] = perf_counter() - start
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(recover(args.input, args.output), indent=2))
