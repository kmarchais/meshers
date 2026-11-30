# Copyright (c) 2026 Kevin Marchais

"""Probe the pinned component and a NURBS re-encoding of the tube control."""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from meshers import generate_cad
from meshers._cad_import import index_shapes, read_solid  # ruff: ignore[import-private-name] - use the CAD route's traversal order.
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_WIRE
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS_Face, TopoDS_Solid
from scipy.spatial import Delaunay

from tools.cad_corpus import METHODS, _configuration, _inspect, _wheel_files


def _surface_probe(faces: list[TopoDS_Face], solid: TopoDS_Solid) -> dict:  # ruff: ignore[too-many-locals] - one facet inventory.
    """Count OCC facets unavailable to any selection of the Qhull tetrahedra.

    Returns:
        Support, trim and facet incidence measurements by imported face.
    """
    BRepMesh_IncrementalMesh(solid, 0.1, theAngDeflection=0.25)
    vertices = {}
    facets = []
    rows = []
    for tag, face in enumerate(faces, 1):
        location = TopLoc_Location()
        mesh = BRep_Tool.Triangulation_s(face, location)
        ids = {}
        for i in range(1, mesh.NbNodes() + 1):
            xyz = mesh.Node(i).Transformed(location.Transformation()).Coord()
            key = tuple(round(v, 7) for v in xyz)
            ids[i] = vertices.setdefault(key, len(vertices))
        patch = [
            tuple(sorted(ids[i] for i in mesh.Triangle(j).Get()))
            for j in range(1, mesh.NbTriangles() + 1)
        ]
        facets.append(patch)
        spline = BRepAdaptor_Surface(face).BSpline()
        rows.append({
            "tag": tag,
            "degrees_uv": [spline.UDegree(), spline.VDegree()],
            "rational": spline.IsURational() or spline.IsVRational(),
            "wires": len(index_shapes(face, TopAbs_WIRE)),
            "edges": len(index_shapes(face, TopAbs_EDGE)),
            "facets": len(patch),
        })
    cloud = np.array(list(vertices))
    cells = Delaunay(cloud).simplices
    candidates = {tuple(sorted(face)) for tet in cells for face in combinations(tet, 3)}
    candidate_edges = {edge for face in candidates for edge in combinations(face, 2)}
    trim_edges = set()
    incidence = Counter()
    for row, patch in zip(rows, facets, strict=True):
        row["missing_facets"] = sum(face not in candidates for face in patch)
        patch_edges = Counter(edge for face in patch for edge in combinations(face, 2))
        incidence.update(patch_edges)
        trim_edges.update(edge for edge, count in patch_edges.items() if count == 1)
    return {
        "vertices": len(cloud),
        "patch_boundary_segments": len(trim_edges),
        "missing_patch_boundary_segments": len(trim_edges - candidate_edges),
        "edge_incidence_histogram": dict(Counter(incidence.values())),
        "faces": rows,
    }


def write_nurbs_tube(tube: Path, output: Path) -> None:
    """Write the canonical tube control as trimmed NURBS for independent meshing.

    Raises:
        RuntimeError: STEP transfer or export failed.
    """
    converted = BRepBuilderAPI_NurbsConvert(read_solid(tube)[0], Copy=True).Shape()
    writer = STEPControl_Writer()
    if (
        writer.Transfer(converted, STEPControl_AsIs) != IFSelect_RetDone
        or writer.Write(str(output)) != IFSelect_RetDone
    ):
        message = "Could not export NURBS tube"
        raise RuntimeError(message)


def _run() -> dict:
    path = _wheel_files()[0]["tutorials/t20_data.step"]
    solid, faces = read_solid(path)
    report = {
        "configuration": _configuration(),
        "occ_skin": _surface_probe(faces, solid),
    }
    tube = Path(__file__).resolve().parents[1] / "benchmarks/cad/fixtures/tube.step"
    with TemporaryDirectory() as folder:
        nurbs = Path(folder) / "tube-nurbs.step"
        write_nurbs_tube(tube, nurbs)
        for model in (path, tube, nurbs):
            cad = _inspect(model)
            row = {"inventory": cad, "routes": {}}
            if model == nurbs:
                control, patches = read_solid(nurbs)
                row["occ_skin"] = _surface_probe(patches, control)
            for method in METHODS.values() if model == path else ["annular"]:
                try:
                    mesh = generate_cad(model, size=cad["max_extent_mm"] / 12, method=method)
                    result = {"tetrahedra": len(mesh.tetrahedra)}
                except ValueError as exc:
                    result = {"rejected": str(exc)}
                row["routes"][method] = result
            report[model.name] = row
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.parse_args().output.write_text(json.dumps(_run(), indent=2) + "\n", encoding="utf-8")
