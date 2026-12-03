# Copyright (c) 2026 Kevin Marchais

"""Import one watertight STEP or IGES solid in millimetres."""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

from OCP.BRep import BRep_Tool
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepLib import BRepLib
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Reader
from OCP.ShapeFix import ShapeFix_Solid
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_COMPOUND, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS, TopoDS_Iterator
from OCP.TopTools import TopTools_IndexedMapOfShape

if TYPE_CHECKING:
    from collections.abc import Iterator
    from pathlib import Path

    from OCP.TopAbs import TopAbs_ShapeEnum
    from OCP.TopoDS import TopoDS_Face, TopoDS_Shape, TopoDS_Solid

# OCCT's IGES translator approximates some trimming curves at its default 1e-5 mm precision.
LINEAR_MM = 1e-5
_MIN_CIRCLE_SEGMENTS = 24


def straight_size_ratio(length: float, size: float) -> float:
    """Allow up to 1e-8 mm of exchange noise, capped at 1e-7 of one interval.

    Returns:
        Adjusted ratio for the subdivision budget check and ceiling.
    """
    # Keep this count consistent with axial_layers in meshers-core.
    return length / size - min(1e-8 / size, 1e-7)


def circle_angle(radius: float, chord_tolerance: float | None) -> float:
    """Return the maximum central angle per chord on a circular CAD edge.

    Returns:
        Angle in radians, capped at one third of a full turn.
    """
    if chord_tolerance is None:
        return math.tau / _MIN_CIRCLE_SEGMENTS
    # Sag = 2 R sin²(angle / 4). This inversion retains precision for small sag.
    return 4 * math.asin(math.sqrt(min(0.25, 0.5 * (chord_tolerance / radius))))


def circle_sectors(radius: float, chord_tolerance: float | None, budget: int) -> int:
    """Set the minimum number of columns around a circular CAD section.

    Returns:
        The number of sectors required by the requested sag.

    Raises:
        ValueError: The arc alone would exceed the tetrahedron budget.
    """
    angle = circle_angle(radius, chord_tolerance)
    if angle == 0 or math.tau / angle > budget:
        msg = "Requested chord tolerance exceeds the tetrahedron budget"
        raise ValueError(msg)
    return math.ceil(math.tau / angle)


def index_shapes(shape: TopoDS_Shape, kind: TopAbs_ShapeEnum) -> TopTools_IndexedMapOfShape:
    """Index unique subshapes.

    Returns:
        A one-based map in Open CASCADE traversal order.
    """
    items = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, items)
    return items


def _parts(shape: TopoDS_Shape) -> Iterator[TopoDS_Shape]:
    if shape.ShapeType() == TopAbs_COMPOUND:
        children = TopoDS_Iterator(shape)
        while children.More():
            yield from _parts(children.Value())
            children.Next()
    else:
        yield shape


def _read_shape(path: Path) -> TopoDS_Shape:
    suffix = path.suffix.lower()
    if suffix in {".igs", ".iges"}:
        reader = IGESControl_Reader()
    elif suffix in {".stp", ".step"}:
        reader = STEPControl_Reader()
    else:
        msg = "Expected a STEP (.step, .stp) or IGES (.iges, .igs) file"
        raise ValueError(msg)
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        msg = f"OpenCASCADE could not read {path}"
        raise OSError(msg)
    if isinstance(reader, STEPControl_Reader):
        reader.SetSystemLengthUnit(1.0)
    else:
        reader.IGESModel().ChangeGlobalSection().SetCascadeUnit(1.0)
    roots = reader.NbRootsForTransfer()
    if not roots or reader.TransferRoots() != roots:
        msg = "OpenCASCADE could not transfer all CAD roots"
        raise ValueError(msg)

    return reader.OneShape()


def _sew_solid(
    shape: TopoDS_Shape,
    faces: list[TopoDS_Face],
    *,
    allow_cavities: bool,
) -> tuple[TopoDS_Solid, list[TopoDS_Face]]:
    sew = BRepBuilderAPI_Sewing(LINEAR_MM)
    sew.Add(shape)
    sew.Perform()
    sewn = sew.SewedShape()
    closed = not (
        sewn.IsNull() or sew.NbFreeEdges() or sew.NbMultipleEdges() or sew.NbDeletedFaces()
    )
    if closed and sewn.ShapeType() == TopAbs_SHELL:
        solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(sewn)).Solid()
    elif closed and allow_cavities:
        solid = _solid_from_shells(sewn)
    else:
        msg = "CAD faces must sew to one watertight shell without loose geometry"
        raise ValueError(msg)
    return solid, [TopoDS.Face_s(sew.ModifiedSubShape(face)) for face in faces]


def _solid_from_shells(sewn: TopoDS_Shape) -> TopoDS_Solid:
    shells = list(_parts(sewn))
    if not shells or any(
        shell.ShapeType() != TopAbs_SHELL or not BRep_Tool.IsClosed_s(shell) for shell in shells
    ):
        msg = "IGES cavity faces must sew to closed shells without loose geometry"
        raise ValueError(msg)
    builder = BRepBuilderAPI_MakeSolid()
    for shell in shells:
        builder.Add(TopoDS.Shell_s(shell))
    fix = ShapeFix_Solid(builder.Solid())
    # Classify and orient the shells while preserving the original face topology.
    fix.FixShellMode = 0
    fix.Perform()
    fixed = fix.Shape()
    if fixed.IsNull() or fixed.ShapeType() != TopAbs_SOLID:
        msg = "Sewn IGES shells must enclose one solid with cavities"
        raise ValueError(msg)
    return TopoDS.Solid_s(fixed)


def read_solid(
    path: Path,
    *,
    allow_cavities: bool = False,
) -> tuple[TopoDS_Solid, list[TopoDS_Face]]:
    """Read one solid in millimetres and orient its shells.

    Returns:
        The validated solid and its oriented faces in the imported OCC tag order.

    Raises:
        ValueError: The file contains extra geometry or cannot form one valid solid.
    """
    shape = _read_shape(path)
    parts = list(_parts(shape))
    # OCC's 1-based face order is the public boundary tag, including for IGES face sets.
    faces = [TopoDS.Face_s(face) for face in index_shapes(shape, TopAbs_FACE)]
    if len(parts) == 1 and parts[0].ShapeType() == TopAbs_SOLID:
        solid = TopoDS.Solid_s(parts[0])
    elif parts and all(part.ShapeType() in {TopAbs_FACE, TopAbs_SHELL} for part in parts):
        is_iges = path.suffix.lower() in {".igs", ".iges"}
        solid, faces = _sew_solid(shape, faces, allow_cavities=allow_cavities and is_iges)
    else:
        msg = "Expected one solid without loose edges, vertices, or additional bodies"
        raise ValueError(msg)

    shells = index_shapes(solid, TopAbs_SHELL)
    valid_shell_count = len(shells) > 0 if allow_cavities else len(shells) == 1
    if (
        not valid_shell_count
        or any(not BRep_Tool.IsClosed_s(shell) for shell in shells)
        or not BRepLib.OrientClosedSolid_s(solid)
        or not BRepCheck_Analyzer(solid).IsValid()
    ):
        msg = (
            "Expected one valid watertight solid"
            if allow_cavities
            else "Expected one valid watertight shell without internal cavities"
        )
        raise ValueError(msg)
    oriented = index_shapes(solid, TopAbs_FACE)
    order = [oriented.FindIndex(face) for face in faces]
    if sorted(order) != list(range(1, len(oriented) + 1)):
        msg = "Sewing changed the CAD face correspondence"
        raise ValueError(msg)
    return solid, [TopoDS.Face_s(oriented.FindKey(i)) for i in order]
