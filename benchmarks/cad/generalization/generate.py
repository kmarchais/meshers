# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Build and check the millimetre CAD generalization fixtures with Open CASCADE."""

from __future__ import annotations

import io
import json
import re
from hashlib import sha256
from importlib.metadata import version
from math import hypot, isclose, pi
from pathlib import Path
from typing import TYPE_CHECKING

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Elips, gp_Pnt, gp_Trsf, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Reader, IGESControl_Writer
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.TCollection import TCollection_HAsciiString
from OCP.TopAbs import (
    TopAbs_COMPOUND,
    TopAbs_EDGE,
    TopAbs_FACE,
    TopAbs_SHELL,
    TopAbs_SOLID,
    TopAbs_VERTEX,
    TopAbs_WIRE,
)
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS, TopoDS_Iterator
from OCP.TopTools import TopTools_IndexedMapOfShape

if TYPE_CHECKING:
    from collections.abc import Callable

    from OCP.TopAbs import TopAbs_ShapeEnum
    from OCP.TopoDS import TopoDS_Shape

OCP_PACKAGE = "cadquery-ocp-novtk"
OCP_VERSION = "7.9.3.1.1"
VOLUME_REL_TOL = 1e-8


def _prism(
    points: list[tuple[float, float, float]],
    sweep: tuple[float, float, float],
) -> TopoDS_Shape:
    profile = BRepBuilderAPI_MakePolygon()
    for point in points:
        profile.Add(gp_Pnt(*point))
    profile.Close()
    cap = BRepBuilderAPI_MakeFace(profile.Wire()).Face()
    return BRepPrimAPI_MakePrism(cap, gp_Vec(*sweep)).Shape()


def _drill(
    solid: TopoDS_Shape,
    bottom: tuple[float, float, float],
    radius: float,
    length: float,
) -> TopoDS_Shape:
    axis = gp_Ax2(gp_Pnt(*bottom), gp_Dir(0, 0, 1))
    cutter = BRepPrimAPI_MakeCylinder(axis, radius, length).Shape()
    return BRepAlgoAPI_Cut(solid, cutter).Shape()


def _two_bore_prism() -> tuple[TopoDS_Shape, dict]:
    dimensions = (38, 24, 8)
    bores = [((12, 11, -1), 5.2), ((22.5, 12.5, -1), 4.8)]
    drill_length = 10
    solid = BRepPrimAPI_MakeBox(*dimensions).Shape()
    for bottom, radius in bores:
        solid = _drill(solid, bottom, radius, drill_length)
    ligament = hypot(22.5 - 12, 12.5 - 11) - sum(radius for _, radius in bores)
    volume = (38 * 24 - pi * sum(radius**2 for _, radius in bores)) * 8
    return solid, {
        "faces": 8,
        "shells": 1,
        "shell_euler_characteristics": [-2],
        "features": ["plane caps", "eccentric through-bores", "narrow inter-bore ligament"],
        "construction": {
            "box_origin": (0, 0, 0),
            "box_dimensions": dimensions,
            "bore_axis_direction": (0, 0, 1),
            "bore_cutters": [
                {"start": bottom, "radius": radius, "length": drill_length}
                for bottom, radius in bores
            ],
            "inter_bore_ligament_mm": ligament,
        },
        "volume_mm3": volume,
        "volume_formula": "8 * (38 * 24 - pi * (5.2^2 + 4.8^2))",
    }


def _skew_plate() -> tuple[TopoDS_Shape, dict]:
    polygon = [(0, 0), (31, 0), (35, 11), (27, 20), (0, 17)]
    sweep = (4, -2, 2.4)
    rotation_axis = (2, -1, 3)
    rotation_rad = 0.57
    solid = _prism([(x, y, 0) for x, y in polygon], sweep)
    rotation = gp_Trsf()
    rotation.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*rotation_axis)), rotation_rad)
    solid = BRepBuilderAPI_Transform(solid, rotation, theCopyGeom=True).Shape()
    area = (
        sum(
            x1 * y2 - x2 * y1
            for (x1, y1), (x2, y2) in zip(
                polygon,
                [*polygon[1:], polygon[0]],
                strict=True,
            )
        )
        / 2
    )
    return solid, {
        "faces": 7,
        "shells": 1,
        "features": ["rotated plane caps", "planar skew walls", "2.4 mm normal thickness"],
        "construction": {
            "polygon_xy_at_z0": polygon,
            "sweep_before_rotation": sweep,
            "rotation_center": (0, 0, 0),
            "rotation_axis_direction": rotation_axis,
            "rotation_rad": rotation_rad,
        },
        "volume_mm3": area * sweep[2],
        "volume_formula": "shoelace area of the input polygon * 2.4",
    }


def _stepped_block() -> tuple[TopoDS_Shape, dict]:
    polygon = [(0, 0), (30, 0), (30, 9), (16, 9), (16, 17), (0, 17)]
    sweep = (0, 20, 0)
    drill_start, radius, drill_length = (9, 10, 11), 3.25, 8
    blank = _prism([(x, 0, z) for x, z in polygon], sweep)
    return _drill(blank, drill_start, radius, drill_length), {
        "faces": 10,
        "shells": 1,
        "features": ["reentrant shoulder", "blind bore wall", "flat bore floor"],
        "construction": {
            "polygon_xz_at_y0": polygon,
            "sweep": sweep,
            "bore_axis_direction": (0, 0, 1),
            "bore_cutter": {"start": drill_start, "radius": radius, "length": drill_length},
            "bore_depth": 6,
        },
        "volume_mm3": (30 * 9 + 16 * 8) * 20 - pi * radius**2 * 6,
        "volume_formula": "(30 * 9 + 16 * 8) * 20 - pi * 3.25^2 * 6",
    }


def _filleted_bracket() -> tuple[TopoDS_Shape, dict]:
    polygon = [(0, 0), (28, 0), (28, 6), (8, 6), (8, 22), (0, 22)]
    sweep = (0, 16, 0)
    rails = {(8, 8, 6): 3, (28, 8, 6): 1.5}
    blank = _prism([(x, 0, z) for x, z in polygon], sweep)
    fillet = BRepFilletAPI_MakeFillet(blank)
    for shape in _subshapes(blank, TopAbs_EDGE):
        edge = TopoDS.Edge_s(shape)
        curve = BRepAdaptor_Curve(edge)
        midpoint = curve.Value((curve.FirstParameter() + curve.LastParameter()) / 2).Coord()
        if midpoint in rails:
            fillet.Add(rails[midpoint], edge)
    drill_start, radius, drill_length = (20, 8, 3), 2.5, 5
    cross_section = 28 * 6 + 8 * 16 + (3**2 - 1.5**2) * (1 - pi / 4)
    return _drill(fillet.Shape(), drill_start, radius, drill_length), {
        "faces": 12,
        "shells": 1,
        "features": ["inside bend fillet", "rounded toe", "blind pocket wall", "flat pocket floor"],
        "construction": {
            "polygon_xz_at_y0": polygon,
            "sweep": sweep,
            "fillets": [{"rail_midpoint": point, "radius": r} for point, r in rails.items()],
            "pocket_axis_direction": (0, 0, 1),
            "pocket_cutter": {"start": drill_start, "radius": radius, "length": drill_length},
            "pocket_depth": 3,
        },
        "volume_mm3": cross_section * 16 - pi * radius**2 * 3,
        "volume_formula": "16 * (28 * 6 + 8 * 16 + (3^2 - 1.5^2) * (1 - pi/4)) - pi * 2.5^2 * 3",
    }


def _elliptic_loft() -> tuple[TopoDS_Shape, dict]:
    sections = [((0, 0, 0), 11, 6), ((2, -1, 9), 8, 5.5), ((3, 1, 20), 5, 3)]
    tolerance = 1e-7
    loft = BRepOffsetAPI_ThruSections(isSolid=True, ruled=False, pres3d=tolerance)
    for center, major, minor in sections:
        frame = gp_Ax2(gp_Pnt(*center), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0))
        ellipse = gp_Elips(frame, major, minor)
        loft.AddWire(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(ellipse).Edge()).Wire())
    solid = loft.Shape()
    return solid, {
        "faces": 3,
        "shells": 1,
        "features": ["elliptical plane caps", "offset taper", "smooth B-spline wall"],
        "construction": {
            "sections": [
                {"center": center, "major_radius": major, "minor_radius": minor}
                for center, major, minor in sections
            ],
            "section_normal": (0, 0, 1),
            "major_axis_direction": (1, 0, 0),
            "loft": {"operation": "BRepOffsetAPI_ThruSections", "solid": True, "ruled": False},
            "loft_tolerance_mm": tolerance,
        },
        "volume_mm3": _volume(solid),
        "volume_formula": "adaptive OCC integration on the source solid",
    }


def _sealed_housing() -> tuple[TopoDS_Shape, dict]:
    outer = (28, 21, 15)
    inner_origin, inner = (4, 3.5, 3), (17, 12, 8)
    blank = BRepPrimAPI_MakeBox(*outer).Shape()
    cavity = BRepPrimAPI_MakeBox(gp_Pnt(*inner_origin), *inner).Shape()
    return BRepAlgoAPI_Cut(blank, cavity).Shape(), {
        "faces": 12,
        "shells": 2,
        "features": ["outer shell", "enclosed chamber shell", "3 mm minimum wall thickness"],
        "construction": {
            "outer_origin": (0, 0, 0),
            "outer_dimensions": outer,
            "chamber_origin": inner_origin,
            "chamber_dimensions": inner,
        },
        "volume_mm3": 28 * 21 * 15 - 17 * 12 * 8,
        "volume_formula": "28 * 21 * 15 - 17 * 12 * 8",
    }


def _subshapes(shape: TopoDS_Shape, kind: TopAbs_ShapeEnum) -> TopTools_IndexedMapOfShape:
    result = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, result)
    return result


def _volume(shape: TopoDS_Shape) -> float:
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props, 1e-10, OnlyClosed=True)
    return props.Mass()


def _shell_euler(shell: TopoDS_Shape) -> int:
    vertices = len(_subshapes(shell, TopAbs_VERTEX))
    # An OCC pole edge collapses to a vertex in the physical boundary.
    edges = sum(
        not BRep_Tool.Degenerated_s(TopoDS.Edge_s(edge)) for edge in _subshapes(shell, TopAbs_EDGE)
    )
    # A trimmed face with h holes contributes 1 - h, including CAD seam edges.
    face_euler = sum(
        2 - len(_subshapes(face, TopAbs_WIRE)) for face in _subshapes(shell, TopAbs_FACE)
    )
    return vertices - edges + face_euler


def _export(path: Path, solid: TopoDS_Shape) -> None:
    stream = io.BytesIO()
    if path.suffix == ".step":
        step = STEPControl_Writer()
        if step.Transfer(solid, STEPControl_AsIs) != IFSelect_RetDone or (
            step.WriteStream(stream) != IFSelect_RetDone
        ):
            msg = f"STEP export failed for {path.name}"
            raise RuntimeError(msg)
        data = re.sub(rb"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d", b"2026-12-04T00:00:00", stream.getvalue())
    else:
        iges = IGESControl_Writer("MM", 1)
        header = iges.Model().ChangeGlobalSection()
        header.SetAuthorName(TCollection_HAsciiString("Meshers"))
        header.SetCompanyName(TCollection_HAsciiString("Meshers"))
        header.SetDate(TCollection_HAsciiString("20261204.000000"))
        header.SetLastChangeDate(TCollection_HAsciiString("20261204.000000"))
        if not iges.AddShape(solid) or not iges.Write(stream):
            msg = f"IGES export failed for {path.name}"
            raise RuntimeError(msg)
        data = stream.getvalue()
    path.write_bytes(data.replace(b"\r\n", b"\n"))


def _read(path: Path) -> TopoDS_Shape:
    reader = STEPControl_Reader() if path.suffix == ".step" else IGESControl_Reader()
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        msg = f"Open CASCADE could not read {path.name}"
        raise RuntimeError(msg)
    if isinstance(reader, STEPControl_Reader):
        reader.SetSystemLengthUnit(1.0)
    else:
        reader.IGESModel().ChangeGlobalSection().SetCascadeUnit(1.0)
    roots = reader.NbRootsForTransfer()
    if roots != 1 or reader.TransferRoots() != roots:
        msg = f"Open CASCADE could not transfer one root for {path.name}"
        raise RuntimeError(msg)
    return reader.OneShape()


def _measure(shape: TopoDS_Shape, expected: dict, name: str) -> dict:
    while shape.ShapeType() == TopAbs_COMPOUND:
        children = TopoDS_Iterator(shape)
        if not children.More():
            msg = f"Empty compound in {name}"
            raise ValueError(msg)
        child = children.Value()
        # Value returns a reference into the iterator. Copy before advancing it.
        solid = child.Oriented(child.Orientation())
        children.Next()
        if children.More():
            msg = f"Multiple compound children in {name}"
            raise ValueError(msg)
        shape = solid
    if shape.ShapeType() != TopAbs_SOLID or not BRepCheck_Analyzer(shape).IsValid():
        msg = f"Expected one valid solid in {name}"
        raise ValueError(msg)
    shells = _subshapes(shape, TopAbs_SHELL)
    if any(not BRep_Tool.IsClosed_s(shell) for shell in shells):
        msg = f"Open shell in {name}"
        raise ValueError(msg)
    euler = sorted(_shell_euler(shell) for shell in shells)
    shell_volumes = sorted((_volume(shell) for shell in shells), reverse=True)
    if euler != expected["shell_euler_characteristics"] or not (
        shell_volumes[0] > 0 and all(v < 0 for v in shell_volumes[1:])
    ):
        msg = f"Unexpected shell topology or orientation in {name}"
        raise ValueError(msg)
    faces = _subshapes(shape, TopAbs_FACE)
    volume = _volume(shape)
    if (len(faces), len(shells)) != (expected["faces"], expected["shells"]) or not isclose(
        volume,
        expected["volume_mm3"],
        rel_tol=VOLUME_REL_TOL,
    ):
        msg = (
            f"Unexpected topology or volume for {name}: "
            f"{len(faces)} faces, {len(shells)} shells, {volume} mm³"
        )
        raise ValueError(msg)
    support_counts: dict[str, int] = {}
    for face in faces:
        support = BRepAdaptor_Surface(TopoDS.Face_s(face)).GetType().name.removeprefix("GeomAbs_")
        support_counts[support] = support_counts.get(support, 0) + 1
    return {
        "solids": 1,
        "shells": len(shells),
        "faces": len(faces),
        "shell_face_counts": sorted(len(_subshapes(shell, TopAbs_FACE)) for shell in shells),
        "shell_euler_characteristics": euler,
        "shell_signed_volumes_mm3": shell_volumes,
        "surface_types": support_counts,
        "volume_mm3": volume,
    }


def write_fixtures(directory: Path, builders: dict[str, Callable]) -> None:
    """Regenerate the CAD files and manifest after validating every imported solid.

    Raises:
        RuntimeError: The installed OCP version differs from the fixture version.
    """
    if version(OCP_PACKAGE) != OCP_VERSION:
        msg = f"Install {OCP_PACKAGE}=={OCP_VERSION} to regenerate the fixtures"
        raise RuntimeError(msg)
    cases = {}
    checksums = {}
    for name, builder in builders.items():
        solid, expected = builder()
        expected.setdefault("shell_euler_characteristics", [2] * expected["shells"])
        _measure(solid, expected, name)
        imports = {}
        for suffix in ("step", "iges"):
            path = directory / f"{name}.{suffix}"
            _export(path, solid)
            imports[suffix] = _measure(_read(path), expected, path.name)
            checksums[path.name] = sha256(path.read_bytes()).hexdigest()
        cases[name] = {"solids": 1, **expected, "imports": imports}
    manifest = {
        "units": "mm",
        "generator": f"{OCP_PACKAGE}=={OCP_VERSION}",
        "volume_relative_tolerance": VOLUME_REL_TOL,
        "cases": cases,
    }
    (directory / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )
    (directory / "SHA256SUMS").write_text(
        "".join(f"{checksums[name]}  {name}\n" for name in sorted(checksums)),
        encoding="ascii",
    )


def main() -> None:
    """Build the original generalization suite."""
    directory = Path(__file__).resolve().parent
    builders = {
        "two-bore-prism": _two_bore_prism,
        "skew-plate": _skew_plate,
        "stepped-block": _stepped_block,
        "filleted-bracket": _filleted_bracket,
        "elliptic-loft": _elliptic_loft,
        "sealed-housing": _sealed_housing,
    }
    write_fixtures(directory, builders)


if __name__ == "__main__":
    main()
