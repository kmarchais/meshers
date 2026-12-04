# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Regenerate the millimetre STEP and solid B-rep IGES fixtures with cadquery-ocp-novtk."""

import io
import re
from pathlib import Path

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Writer
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TCollection import TCollection_HAsciiString
from OCP.TopoDS import TopoDS_Shape


def _tilted_tube(
    offset: float = 0.717,
    *,
    inner: float = 3,
    outer: float = 5,
    height: float = 4,
) -> TopoDS_Shape:
    center, direction = gp_Pnt(-19, 27, -16), gp_Dir(-2, 3, 7)
    radial = gp_Dir(3, 2, 0)
    outer_axis = gp_Ax2(center, direction, radial)
    inner_axis = gp_Ax2(center, direction, radial.Rotated(gp_Ax1(center, direction), offset))
    return BRepAlgoAPI_Cut(
        BRepPrimAPI_MakeCylinder(outer_axis, outer, height).Shape(),
        BRepPrimAPI_MakeCylinder(inner_axis, inner, height).Shape(),
    ).Shape()


def main() -> None:
    """Write the exchange files, normalizing the dates in the exchange headers.

    Raises:
        RuntimeError: Open CASCADE failed to export a solid.
    """
    box = BRepPrimAPI_MakeBox(12.0, 8.0, 4.0).Shape()
    tube = BRepAlgoAPI_Cut(
        BRepPrimAPI_MakeCylinder(5.0, 4.0).Shape(),
        BRepPrimAPI_MakeCylinder(3.0, 4.0).Shape(),
    ).Shape()
    axis = gp_Ax2(gp_Pnt(4.0, 3.0, 0.0), gp_Dir(0.0, 0.0, 1.0))
    plate = BRepAlgoAPI_Cut(box, BRepPrimAPI_MakeCylinder(axis, 1.5, 4.0).Shape()).Shape()
    axis.SetLocation(gp_Pnt(4.0, 0.0, 0.0))
    notch = BRepAlgoAPI_Cut(box, BRepPrimAPI_MakeCylinder(axis, 1.5, 4.0).Shape()).Shape()
    rotation = gp_Trsf()
    rotation.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 2, 3)), 0.63)
    solids = {
        "box": box,
        "tube": tube,
        "plate": plate,
        "notch": notch,
        "tilted-offset-tube": _tilted_tube(),
        "rotated-notch": BRepBuilderAPI_Transform(notch, rotation, theCopyGeom=True).Shape(),
    }
    for name, solid in solids.items():
        target = Path(__file__).with_name(name)
        step = STEPControl_Writer()
        stream = io.BytesIO()
        if step.Transfer(solid, STEPControl_AsIs) != IFSelect_RetDone or (
            step.WriteStream(stream) != IFSelect_RetDone
        ):
            msg = f"STEP export failed for {name}"
            raise RuntimeError(msg)
        data = re.sub(rb"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d", b"2026-11-30T00:00:00", stream.getvalue())
        target.with_suffix(".step").write_bytes(data.replace(b"\r\n", b"\n"))
        iges = IGESControl_Writer("MM", 1)
        header = iges.Model().ChangeGlobalSection()
        header.SetAuthorName(TCollection_HAsciiString("Meshers"))
        header.SetCompanyName(TCollection_HAsciiString("Meshers"))
        header.SetDate(TCollection_HAsciiString("20261130.000000"))
        header.SetLastChangeDate(TCollection_HAsciiString("20261130.000000"))
        stream = io.BytesIO()
        if not iges.AddShape(solid) or not iges.Write(stream):
            msg = f"IGES export failed for {name}"
            raise RuntimeError(msg)
        target.with_suffix(".iges").write_bytes(stream.getvalue().replace(b"\r\n", b"\n"))


if __name__ == "__main__":
    main()
