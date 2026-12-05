# Copyright (c) 2026 Kevin Marchais

"""Extract oriented face planes for the feature remeshing study."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from meshers import MAX_CONSTRAINTS
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Line, GeomAbs_Plane
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FORWARD, TopAbs_REVERSED, TopAbs_VERTEX
from OCP.TopoDS import TopoDS

from .exchange import LINEAR_MM, index_shapes

if TYPE_CHECKING:
    from meshers.volume import Field
    from OCP.TopoDS import TopoDS_Face, TopoDS_Solid


def _supports(
    solid: TopoDS_Solid,
    faces: list[TopoDS_Face],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if len(faces) > MAX_CONSTRAINTS:
        msg = f"This build accepts at most {MAX_CONSTRAINTS} polyhedral CAD faces"
        raise ValueError(msg)
    if any(
        BRepAdaptor_Curve(TopoDS.Edge_s(edge)).GetType() != GeomAbs_Line
        for edge in index_shapes(solid, TopAbs_EDGE)
    ):
        msg = "Polyhedral CAD requires straight edges and planar faces"
        raise ValueError(msg)
    vertices = index_shapes(solid, TopAbs_VERTEX)
    xyz = np.array([BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)).Coord() for v in vertices])
    origins, normals = [], []
    for face in faces:
        surface = BRepAdaptor_Surface(face)
        if surface.GetType() != GeomAbs_Plane or face.Orientation() not in {
            TopAbs_FORWARD,
            TopAbs_REVERSED,
        }:
            msg = "Polyhedral CAD requires oriented planar faces"
            raise ValueError(msg)
        plane = surface.Plane().Position()
        normal = plane.XDirection().Crossed(plane.YDirection())
        if face.Orientation() == TopAbs_REVERSED:
            normal.Reverse()
        origin = plane.Location().Coord()
        distances = (xyz - origin) @ normal.Coord()
        incident = np.zeros(len(xyz), dtype=bool)
        incident[[vertices.FindIndex(v) - 1 for v in index_shapes(face, TopAbs_VERTEX)]] = True
        if not np.all(abs(distances[incident]) <= LINEAR_MM) or np.any(
            distances[~incident] > LINEAR_MM,
        ):
            msg = "Each oriented face must support the entire convex CAD solid"
            raise ValueError(msg)
        if not np.all(distances[~incident] < -LINEAR_MM):
            msg = "Coplanar split faces or unresolved vertices make CAD face labels ambiguous"
            raise ValueError(msg)
        origins.append(origin)
        normals.append(normal.Coord())
    return xyz, np.array(origins), np.array(normals)


def _plane_field(origin: np.ndarray, normal: np.ndarray) -> Field:
    px, py, pz = origin
    a, b, c = normal

    def distance(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
        return (x - px) * a + (y - py) * b + (z - pz) * c

    return distance
