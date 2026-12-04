# Copyright (c) 2026 Kevin Marchais
"""Measure four CAD trim endpoints independently of annular grid construction."""

import argparse
import math
import tempfile
from pathlib import Path
from unittest.mock import patch

import meshers
import numpy as np
from meshers._cad_import import index_shapes, read_solid  # ruff: ignore[import-private-name] - Inspect the exact annulus and run the existing pressure comparison.
from meshers._cad_profile import read_annulus  # ruff: ignore[import-private-name] - Inspect the exact annulus and run the existing pressure comparison.
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.gp import gp_Ax1, gp_Cylinder, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.IGESControl import IGESControl_Writer
from OCP.ShapeAnalysis import ShapeAnalysis_CanonicalRecognition
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_VERTEX
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS, TopoDS_Face, TopoDS_Shape

from benchmarks.cad.fixtures.generate import _tilted_tube  # ruff: ignore[import-private-name] - Inspect the exact annulus and run the existing pressure comparison.
from demos.solver import cad_annular_hex8 as pressure
from demos.solver.reporting import write_json_line

TRIM_ENDPOINTS = 4
DELTA = 1.21e-9
CASES = {
    "positive": (DELTA, 3, 5, 4, 0.6),
    "wrapped": (math.tau - DELTA, 3, 5, 4, 0.6),
    "below-tie": (math.pi / 53 - DELTA, 3, 5, 4, 0.6),
    "above-tie": (math.pi / 53 + DELTA, 3, 5, 4, 0.6),
    "thin": (DELTA, 4.9, 5, 4, 0.6),
    "scaled": (DELTA, 0.3, 0.5, 0.4, 0.06),
}
CASES.update(dict.fromkeys(("translated", "rotated", "rotated-offset"), CASES["scaled"]))
CASES["rotated-offset"] = (0.717, *CASES["scaled"][1:])


def endpoints(shape: TopoDS_Shape, targets: np.ndarray) -> np.ndarray:
    """Return the four BRep vertices ordered by the nominal trim endpoints."""
    vertices = index_shapes(shape, TopAbs_VERTEX)
    np.testing.assert_equal(vertices.Extent(), TRIM_ENDPOINTS)
    xyz = np.array([BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)).Coord() for v in vertices])
    return nearest(xyz, targets)


def nearest(xyz: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """Return distinct mesh vertices nearest the four trim endpoints."""
    indices = [np.linalg.norm(xyz - point, axis=1).argmin() for point in targets]
    np.testing.assert_equal(len(set(indices)), TRIM_ENDPOINTS)
    return xyz[indices]


def separation(points: np.ndarray, cap: int = 0) -> float:
    """Return the signed angle between wall endpoints on one cap."""
    local = (points - pressure.ORIGIN) @ pressure.FRAME
    angles = np.arctan2(local[:, 1], local[:, 0])
    return math.remainder(angles[cap] - angles[cap + 2], math.tau)


def probe(case: str, ext: str, route: str, folder: Path) -> dict[str, object]:
    """Return trim and pressure measurements in the transformed fixture frame."""
    phase, inner, outer, height, _ = CASES[case]
    solid = _tilted_tube(phase, inner=inner, outer=outer, height=height)
    transform = gp_Trsf()
    if case == "translated":
        transform.SetTranslation(gp_Vec(23, -35, 18))
    elif case.startswith("rotated"):
        axis = (4, -1, 2) if case == "rotated" else (-3, 5, 1)
        transform.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(*axis)), 0.83)
    if case in {"translated", "rotated", "rotated-offset"}:
        solid = BRepBuilderAPI_Transform(solid, transform, theCopyGeom=True).Shape()
    origin = gp_Pnt(*pressure.ORIGIN).Transformed(transform).Coord()
    frame = np.array([gp_Vec(*v).Transformed(transform).Coord() for v in pressure.FRAME.T]).T
    with patch.multiple(pressure, ORIGIN=np.array(origin), FRAME=frame):
        return _measure_case(solid, case, ext, route, folder)


def _supports(path: Path, faces: list[TopoDS_Face], nominal: np.ndarray) -> dict[str, object]:  # ruff: ignore[too-many-locals] - OCC curve, face and vertex handles belong to the same rim measurement.
    center, _, _, sweep, _, _, walls, caps, _ = read_annulus(path)
    axial = pressure.FRAME[:, 2]
    frame = {
        "center_to_source_axis_mm": np.linalg.norm(np.cross(center - pressure.ORIGIN, axial)),
        "axis_sin": np.linalg.norm(np.cross(sweep / np.linalg.norm(sweep), axial)),
    }
    rims = []
    for wall in walls:
        face = faces[wall - 1]
        cylinder = gp_Cylinder()
        np.testing.assert_equal(
            ShapeAnalysis_CanonicalRecognition(face).IsCylinder(1e-7, cylinder),
            desired=True,
        )
        axis = cylinder.Axis()
        direction = np.array(axis.Direction().Coord())
        wall_edges = index_shapes(face, TopAbs_EDGE)
        for cap in caps:
            plane = faces[cap - 1]
            (edge,) = [
                TopoDS.Edge_s(e) for e in index_shapes(plane, TopAbs_EDGE) if wall_edges.Contains(e)
            ]
            vertex = TopExp.FirstVertex_s(edge)
            point = BRep_Tool.Pnt_s(vertex)
            curve = BRepAdaptor_Curve(edge)
            gaps = []
            for support in (plane, face):
                trim = BRepAdaptor_Curve2d(edge, support)
                uv = trim.Value(trim.FirstParameter())
                gaps.append(point.Distance(BRepAdaptor_Surface(support).Value(*uv.Coord())))
            rims.append({
                "endpoint": ("inner-bottom", "inner-top", "outer-bottom", "outer-top")[
                    np.argmin(np.linalg.norm(nominal - point.Coord(), axis=1))
                ],
                "wall_axis_sin": np.linalg.norm(np.cross(direction, axial)),
                "wall_axis_offset_mm": np.linalg.norm(
                    np.cross(axis.Location().Coord() - pressure.ORIGIN, direction),
                ),
                "edge_endpoint_gap_mm": point.Distance(curve.Value(curve.FirstParameter())),
                "cap_wall_pcurve_gaps_mm": gaps,
                "vertex_edge_cap_wall_tolerances_mm": [
                    BRep_Tool.Tolerance_s(x) for x in (vertex, edge, plane, face)
                ],
            })
    return {"frame": frame, "rims": rims}


def _measure_case(  # ruff: ignore[too-many-locals] - Measure one fixture through export, import, meshing and solve in the same frame.
    solid: TopoDS_Shape,
    case: str,
    ext: str,
    route: str,
    folder: Path,
) -> dict[str, object]:
    phase, inner, outer, height, size = CASES[case]
    nominal = (
        np.array([
            (r * math.cos(a), r * math.sin(a), z)
            for r, a in ((inner, phase), (outer, 0))
            for z in (0, height)
        ])
        @ pressure.FRAME.T
        + pressure.ORIGIN
    )
    original = endpoints(solid, nominal)
    path = folder / f"tilted-offset-tube.{ext}"
    if ext == "step":
        writer = STEPControl_Writer()
        writer.Transfer(solid, STEPControl_AsIs)
    else:
        writer = IGESControl_Writer("MM", 1)
        writer.AddShape(solid)
    writer.Write(str(path))
    shape, faces = read_solid(path)
    imported = endpoints(shape, original)
    row = {
        "case": case,
        "format": ext,
        "route": route,
        "source_rad": separation(original),
        "imported_rad": separation(imported),
        "export_mm": np.linalg.norm(imported - original, axis=1).max(),
    }
    try:
        mesh, _ = pressure._generate(path, size, route)  # ruff: ignore[private-member-access] - Inspect the exact annulus and run the existing pressure comparison.
    except Exception as exc:
        if route != "gmsh":
            raise
        return dict(row, generation_error=str(exc).strip())
    returned = nearest(mesh.points, imported)
    row.update(
        returned_rad=separation(returned),
        imported_top_rad=separation(imported, 1),
        returned_top_rad=separation(returned, 1),
        mesh_mm=np.linalg.norm(returned - imported, axis=1).max(),
        bound_mm3=mesh.diagnostics["minimum_jacobian_bound"],
        cells=len(mesh.hexahedra),
    )
    if route == "meshers":
        np.testing.assert_array_equal(returned, imported)
        row["supports"] = _supports(path, faces, nominal)
        opts = {"method": "annular-hex8", "size": size}
        exact = meshers.generate_cad(path, max_tetrahedra=row["cells"], **opts)
        np.testing.assert_array_equal(exact.points, mesh.points)
        with np.testing.assert_raises_regex(ValueError, "budget"):
            meshers.generate_cad(path, max_tetrahedra=row["cells"] - 1, **opts)
    with (
        patch.object(pressure, "OFFSET", phase),
        patch.multiple(pressure.tube, INNER=inner, OUTER=outer, HEIGHT=height),
    ):
        result = pressure._measure(path, size, route)  # ruff: ignore[private-member-access] - Inspect the exact annulus and run the existing pressure comparison.
    return dict(
        row,
        **{
            k: result[k]
            for k in (
                "grid_cells",
                "free_dofs",
                "seam_nodes",
                "relative_error",
                "accepted",
                "generation_seconds",
                "assembly_seconds",
                "solve_seconds",
                "readback_seconds",
                "peak_bytes",
                "hardware",
            )
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("format", choices=("step", "iges"))
    parser.add_argument("route", choices=("meshers", "gmsh"))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        write_json_line(probe(args.case, args.format, args.route, Path(folder)))
