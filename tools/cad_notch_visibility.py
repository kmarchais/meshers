# Copyright (c) 2026 Kevin Marchais
"""Measure a necessary CAD kernel bound and trial a piece-local OCC split."""
import time

import numpy as np
from meshers._cad_import import index_shapes
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Splitter
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.gp import gp_Dir, gp_Pln
from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_ListOfShape
from scipy.optimize import linprog


def trial(piece, history, deflection):
    from tools.cad_partition import _anchor, _cad_bounds, _tessellate

    start = time.perf_counter()
    lower, upper = _cad_bounds(piece)
    normals = [*np.eye(3), *-np.eye(3)]
    offsets = [*upper, *-lower]
    shared = []
    for face in index_shapes(piece, TopAbs_FACE):
        if not any(face.IsSame(source) for source in history):
            shared.append(face)
        surface = BRepAdaptor_Surface(TopoDS.Face_s(face))
        if surface.GetType() != GeomAbs_Cylinder:
            continue
        cylinder = surface.Cylinder()
        angles = [surface.FirstUParameter(), surface.LastUParameter()]
        for angle in angles:
            point = np.array(surface.Value(angle, surface.FirstVParameter()).Coord())
            radial = np.array(cylinder.XAxis().Direction().Coord()) * np.cos(angle)
            radial += np.array(cylinder.YAxis().Direction().Coord()) * np.sin(angle)
            normals.append(-radial)  # Material lies outside the notch cylinder.
            offsets.append(-radial @ point)
    if len(normals) == 6:
        raise ValueError("Expected cylindrical notch face")
    bound = linprog([0, 0, 0, -1], A_ub=np.column_stack((normals, np.ones(len(normals)))),
                    b_ub=offsets, bounds=(None, None), method="highs-ds")
    if not bound.success:
        raise ValueError(bound.message)
    # Bisect the notch arc in the failing piece with a radial plane.
    angle = np.mean(angles)
    normal = np.cos(angle) * np.array(cylinder.YAxis().Direction().Coord())
    normal -= np.sin(angle) * np.array(cylinder.XAxis().Direction().Coord())
    plane = gp_Pln(cylinder.Location(), gp_Dir(*normal))
    extent = 2 * np.linalg.norm(upper - lower)
    args, tools = TopTools_ListOfShape(), TopTools_ListOfShape()
    args.Append(piece)
    tools.Append(BRepBuilderAPI_MakeFace(plane, -extent, extent, -extent, extent).Face())
    split = BRepAlgoAPI_Splitter()
    split.SetArguments(args)
    split.SetTools(tools)
    split.SetNonDestructive(True)
    split.Build()
    if not split.IsDone():
        raise ValueError("Local OCC split failed")
    shape = split.Shape()
    faces = index_shapes(shape, TopAbs_FACE)
    changed = sum(not faces.Contains(f) or bool(list(split.Modified(f))) for f in shared)
    ids, facets, _, xyz = _tessellate(shape, {}, deflection)
    altitudes = []
    for child in index_shapes(shape, TopAbs_SOLID):
        shell = []
        for face in index_shapes(child, TopAbs_FACE):
            triangles = facets[ids.FindIndex(face) - 1]
            shell.append(triangles[:, [0, 2, 1]] if face.Orientation() == TopAbs_REVERSED else triangles)
        try:
            altitudes.append({"altitude_mm": _anchor(xyz, np.vstack(shell))[1]})
        except ValueError as exc:
            altitudes.append({"rejection": str(exc)})
    return dict(cad_kernel_upper_bound_mm=bound.x[3], changed_shared_faces=changed,
                shared_faces=len(shared), children=altitudes,
                repair_trial_seconds=time.perf_counter() - start)


def radial_bisectors(shape, planes=None):
    """Bisect each distinct cylindrical trim of the Cartesian partition."""
    if planes is None:
        planes = {}
    for face in index_shapes(shape, TopAbs_FACE):
        surface = BRepAdaptor_Surface(TopoDS.Face_s(face))
        if surface.GetType() != GeomAbs_Cylinder:
            continue
        cylinder = surface.Cylinder()
        angle = (surface.FirstUParameter() + surface.LastUParameter()) / 2
        normal = np.cos(angle) * np.array(cylinder.YAxis().Direction().Coord())
        normal -= np.sin(angle) * np.array(cylinder.XAxis().Direction().Coord())
        if normal[np.argmax(abs(normal))] < 0:
            normal *= -1
        key = tuple(np.round([*normal, normal @ cylinder.Location().Coord()], 10))
        planes[key] = gp_Pln(cylinder.Location(), gp_Dir(*normal))
    return list(planes.values())
