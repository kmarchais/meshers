# Copyright (c) 2026 Kevin Marchais
"""Reproduce the two mismatched IGES semicircles and export the locally sewn solid."""

import argparse
from pathlib import Path

import numpy as np
from meshers._cad_import import _read_shape, index_shapes  # ruff: ignore[import-private-name] - use the CAD importer and its face order.
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL
from OCP.TopoDS import TopoDS


def _report_edge_errors(faces: list) -> None:
    for label, edge_id in [(1, 7), (1, 8), (19, 4), (20, 4)]:
        face = TopoDS.Face_s(faces[label - 1])
        edge = TopoDS.Edge_s(list(index_shapes(face, TopAbs_EDGE))[edge_id - 1])
        curve = BRepAdaptor_Curve(edge)
        uv = BRepAdaptor_Curve2d(edge, face)
        surface = BRepAdaptor_Surface(face)
        samples = []
        for t in np.linspace(curve.FirstParameter(), curve.LastParameter(), 257):
            point = curve.Value(t)
            on_face = surface.Value(*uv.Value(t).Coord())
            samples.append((abs(np.hypot(point.X(), point.Z()) - 11), point.Distance(on_face)))
        print(  # ruff: ignore[print] - CLI measurements.
            label,
            edge_id,
            curve.Degree(),
            "radial and pcurve errors (mm)",
            np.max(samples, axis=0),
        )


def main() -> None:
    """Compare local sewing tolerances and export the recovered T20 solid.

    Raises:
        ValueError: The shell is invalid or IGES export fails.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tolerance-only", action="store_true")
    args = parser.parse_args()
    source = Path(__file__).resolve().parents[1] / "benchmarks/cad/partition/t20.iges"
    faces = list(index_shapes(_read_shape(source), TopAbs_FACE))
    _report_edge_errors(faces)
    for tolerance in (1e-5, 1.5e-4, 2e-4):
        local = BRepBuilderAPI_Sewing(tolerance)
        for label in (1, 19, 20):
            local.Add(faces[label - 1])
        local.Perform()
        final = BRepBuilderAPI_Sewing(1e-5)
        final.Add(local.SewedShape())
        for label, face in enumerate(faces, 1):
            if label not in {1, 19, 20}:
                final.Add(face)
        final.Perform()
        print(tolerance, "mm local sewing tolerance,", final.NbFreeEdges(), "free edges")  # ruff: ignore[print] - CLI measurements.
    if not args.tolerance_only:
        # OCCT mode 3 prefers the IGES model-space curves when both forms exist.
        option = "read.surfacecurve.mode"
        previous = Interface_Static.IVal_s(option)
        try:
            Interface_Static.SetIVal_s(option, 3)
            faces[0] = next(iter(index_shapes(_read_shape(source), TopAbs_FACE)))
        finally:
            Interface_Static.SetIVal_s(option, previous)
        final = BRepBuilderAPI_Sewing(1e-5)
        for face in faces:
            final.Add(face)
        final.Perform()
    (shell,) = index_shapes(final.SewedShape(), TopAbs_SHELL)
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(shell)).Solid()
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, props, Eps=1e-9, OnlyClosed=True)
    if (
        final.NbFreeEdges()
        or not shell.Closed()
        or not BRepCheck_Analyzer(solid).IsValid()
        or props.Mass() <= 0
    ):
        msg = "Invalid recovered solid"
        raise ValueError(msg)
    print("Signed volume (mm³)", props.Mass())  # ruff: ignore[print] - CLI measurements.
    writer = IGESControl_Writer("MM", 1)
    if not writer.AddShape(solid) or not writer.Write(str(args.output)):
        msg = "Failed to write recovered IGES solid"
        raise ValueError(msg)


if __name__ == "__main__":
    main()
