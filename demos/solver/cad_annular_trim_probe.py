# Copyright (c) 2026 Kevin Marchais
"""Measure four CAD trim endpoints independently of annular grid construction."""

import argparse
import json
import math
import tempfile
from pathlib import Path
from unittest.mock import patch

import meshers
import numpy as np
from meshers._cad_import import index_shapes, read_solid
from OCP.BRep import BRep_Tool
from OCP.IGESControl import IGESControl_Writer
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_VERTEX
from OCP.TopoDS import TopoDS

from benchmarks.cad.fixtures.generate import _tilted_tube
from demos.solver import cad_annular_hex8 as pressure

DELTA = 1.21e-9
CASES = {
    "positive": (DELTA, 3, 5, 4, 0.6),
    "wrapped": (math.tau - DELTA, 3, 5, 4, 0.6),
    "below-tie": (math.pi / 53 - DELTA, 3, 5, 4, 0.6),
    "above-tie": (math.pi / 53 + DELTA, 3, 5, 4, 0.6),
    "thin": (DELTA, 4.9, 5, 4, 0.6),
    "scaled": (DELTA, 0.3, 0.5, 0.4, 0.06),
}


def endpoints(shape, targets):
    vertices = index_shapes(shape, TopAbs_VERTEX)
    assert vertices.Extent() == 4
    xyz = np.array([BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)).Coord() for v in vertices])
    return nearest(xyz, targets)


def nearest(xyz, targets):
    indices = [np.linalg.norm(xyz - point, axis=1).argmin() for point in targets]
    assert len(set(indices)) == 4
    return xyz[indices]


def phase_at_bottom(points):
    local = (points - pressure.ORIGIN) @ pressure.FRAME
    angles = np.arctan2(local[:, 1], local[:, 0])
    return math.remainder(angles[0] - angles[2], math.tau)


def probe(case, ext, route, folder):
    phase, inner, outer, height, size = CASES[case]
    solid = _tilted_tube(phase, inner=inner, outer=outer, height=height)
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
    imported = endpoints(read_solid(path)[0], original)
    row = dict(
        case=case,
        format=ext,
        route=route,
        source_rad=phase_at_bottom(original),
        imported_rad=phase_at_bottom(imported),
        export_mm=np.linalg.norm(imported - original, axis=1).max(),
    )
    try:
        mesh, _ = pressure._generate(path, size, route)
    except Exception as exc:
        if route != "gmsh":
            raise
        return dict(row, generation_error=str(exc).strip())
    returned = nearest(mesh.points, imported)
    row.update(
        returned_rad=phase_at_bottom(returned),
        mesh_mm=np.linalg.norm(returned - imported, axis=1).max(),
        bound_mm3=mesh.diagnostics["minimum_jacobian_bound"],
        cells=len(mesh.hexahedra),
    )
    if route == "meshers":
        opts = dict(method="annular-hex8", size=size)
        exact = meshers.generate_cad(path, max_tetrahedra=row["cells"], **opts)
        np.testing.assert_array_equal(exact.points, mesh.points)
        try:
            meshers.generate_cad(path, max_tetrahedra=row["cells"] - 1, **opts)
        except ValueError as exc:
            assert "budget" in str(exc)
        else:
            raise AssertionError("Undersized budget accepted")
    with (
        patch.object(pressure, "OFFSET", phase),
        patch.multiple(pressure.tube, INNER=inner, OUTER=outer, HEIGHT=height),
    ):
        result = pressure._measure(path, size, route)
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
        print(json.dumps(probe(args.case, args.format, args.route, Path(folder))))
