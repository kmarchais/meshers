# Copyright (c) 2026 Kevin Marchais
"""Replay cubic and stress-selected settings on transverse notch tension."""

import argparse
import importlib
import itertools
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import cad_plate_bore as stress
import numpy as np
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

plate = stress.plate
cad = stress.cad
REFERENCE = cad.CAD / "corpus/2026-12-01-notch-stress.json"
BORE_REFERENCE = cad.CAD / "corpus/2026-12-01-plate-bore.json"
# route, bulk or cap spacing, layer count or local wall size
SETTINGS = [
    ("prism", 1.125, 3),
    ("prism", 1.3, 1),
    ("prism-sag", 3, 0.025),
    ("gmsh-local", 3, 1),
    ("gmsh-local", 3, 0.75),
    ("gmsh-local", 2, 1),
    ("gmsh", 0.98, 0),
    ("gmsh", 1.1, 0),
    ("gmsh", 1.11, 0),
]


def measure(
    shape,
    ext,
    index,
    holdout,
    *,
    settings=SETTINGS,
    solve=stress.solve_mesh,
    extent_mm=plate.RADIUS,
    order=2,
    rim_growth=None,
):
    route, size, setting = settings[index]
    stem = "notch" if shape == "original" else "rotated-notch"
    if shape == "bore":
        stem = "plate"
    path = (holdout if shape == "holdout" else cad.FIXTURES) / f"{stem}.{ext}"
    digest = cad._digest(path)
    if shape != "holdout":
        assert digest == cad._hashes()[path.name]
    transform = gp_Trsf()
    if shape == "release":
        transform.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 2, 3)), 0.63)
    if shape == "holdout":
        transform.SetRotation(gp_Ax1(gp_Pnt(-4, 7, 2), gp_Dir(3, -2, 5)), 1.17)
    inverse = transform.Inverted()
    matrix = np.array([[inverse.Value(i, j) for j in range(1, 5)] for i in range(1, 4)])
    start = perf_counter()
    supports, bounds = [], {}
    for tag, face in enumerate(plate.read_solid(path)[1], 1):
        supports.append(plate._support(face).Transformed(inverse))
        xs = [
            plate.BRep_Tool.Pnt_s(plate.TopoDS.Vertex_s(v)).Transformed(inverse).X()
            for v in plate.index_shapes(face, plate.TopAbs_VERTEX)
        ]
        bounds[tag] = min(xs), max(xs)
    before = perf_counter()
    if route.startswith("prism") or route in {"graded-prism", "lattice-prism"}:
        m = plate.meshers.generate_cad(
            path,
            method="prism" if route.startswith("prism") else route,
            size=size,
            order=order,
            axial_layers=setting if route == "prism" else None,
            chord_tolerance=setting if route != "prism" else None,
            **({"rim_growth": rim_growth} if rim_growth is not None else {}),
        )
        if route == "prism":
            assert m.diagnostics["layers"] == setting
        xyz, cells, faces, tags = m.points, m.tetrahedra, m.surface, m.boundary_tags
    else:

        def prepare(gmsh):
            gmsh.option.setNumber("Mesh.MeshSizeMin", setting)

            if route in {"gmsh-field", "gmsh-field-hxt"}:
                # Distance to the circular wall in specimen coordinates.
                local = [
                    "("
                    + "+".join(
                        f"({c:.17g})*{v}" for c, v in zip(row, ("x", "y", "z", "1"), strict=True)
                    )
                    + ")"
                    for row in matrix[:2]
                ]
                dy = f"({local[1]}-3)" if shape == "bore" else local[1]
                distance = f"(Sqrt(({local[0]}-4)^2+{dy}^2)-{plate.RADIUS})"
                field = gmsh.model.mesh.field
                tag = field.add("MathEval")
                field.setString(
                    tag, "F", f"{setting}+({size}-{setting})*Min(1,Max(0,{distance}/{extent_mm}))"
                )
                field.setAsBackgroundMesh(tag)
                return

            def local_size(dim, tag, x, y, z, lc):
                lx, ly, _ = matrix[:, :3] @ [x, y, z] + matrix[:, 3]
                distance = max(
                    0, np.hypot(lx - 4, ly - (3 if shape == "bore" else 0)) - plate.RADIUS
                )
                return setting + (size - setting) * min(1, distance / extent_mm)

            gmsh.model.mesh.setSizeCallback(local_size)

        sizing = prepare if route in {"gmsh-local", "gmsh-field", "gmsh-field-hxt"} else None
        if order == 1:
            xyz, cells, faces, tags = cad._gmsh_arrays(
                importlib.import_module("gmsh"),
                path,
                size,
                "gmsh-hxt" if route.endswith("-hxt") else "gmsh-delaunay",
                import_options=plate.IMPORT_OPTIONS,
                prepare=sizing,
            )
        else:
            xyz, cells, faces, tags = stress.tet.gmsh_quadratic(
                path,
                size,
                import_options=plate.IMPORT_OPTIONS,
                prepare=sizing,
            )
    generation = perf_counter() - before
    xyz = xyz @ matrix[:, :3].T + matrix[:, 3]
    if order == 1:
        faces, tags = stress.tet.linear._exterior(cells, faces, tags)
    else:
        faces, tags = stress.tet.quadratic_exterior(xyz, cells, faces, tags)
    assert set(tags) == set(range(1, 8 if shape == "bore" else 9))
    mesh = plate.meshers.Mesh(xyz, cells, faces, tags, (), {})
    with tempfile.TemporaryDirectory() as folder:
        skin = Path(folder) / "skin.vtkhdf"
        mesh.write_vtkhdf(skin, surface=True)
        reader = vtkHDFReader()
        reader.SetFileName(str(skin))
        reader.Update()
        grid = reader.GetOutput()
        read_faces = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(faces.shape)
        read_tags = vtk_to_numpy(grid.GetCellData().GetArray("BoundaryTag"))
        np.testing.assert_array_equal(read_faces, faces)
        np.testing.assert_array_equal(read_tags, tags)
        row = solve(
            xyz,
            cells,
            read_faces,
            read_tags,
            supports,
            generation,
            None if shape == "bore" else bounds,
        )
    row["pipeline_s"] = perf_counter() - start
    if solve is stress.solve_mesh:
        reference = BORE_REFERENCE if shape == "bore" else REFERENCE
        stress._assess(row, json.loads(reference.read_text())["reference"])
    return dict(sha256=digest, **row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", nargs=3)
    args = parser.parse_args()
    if args.case:
        shape, ext, index = args.case
        args.output.write_text(json.dumps(measure(shape, ext, int(index), args.holdout)))
        return
    config = cad._configuration()
    for key in ("gmsh_algorithm_3d", "gmsh_sweep"):
        config.pop(key)
    config["gmsh_options"].update(
        plate.IMPORT_OPTIONS, **{"Mesh.Algorithm3D": 1, "Mesh.ElementOrder": 2}
    )
    data = dict(
        configuration=config,
        settings=SETTINGS,
        reference=json.loads(REFERENCE.read_text())["reference"],
        runs=[],
    )
    cases = list(
        itertools.product(
            range(1, 4), ("original", "release", "holdout"), ("step", "iges"), range(len(SETTINGS))
        )
    )
    with (
        tempfile.TemporaryDirectory() as folder,
        Job(parts=["solves"]) as job,
        job.part("solves") as part,
    ):
        out = Path(folder) / "worker.json"
        for i, (repeat, shape, ext, index) in enumerate(cases):
            part.update(
                i / len(cases),
                f"{shape} {ext} {SETTINGS[index][0]}",
                repeat=repeat,
                worker=i + 1,
                force=True,
            )
            proc = subprocess.run(
                [sys.executable, __file__, args.holdout, out, "--case", shape, ext, str(index)],
                capture_output=True,
                text=True,
            )
            row = (
                json.loads(out.read_text())
                if proc.returncode == 0
                else dict(status="failed", error=proc.stderr.splitlines()[-1:] or proc.returncode)
            )
            data["runs"].append(dict(shape=shape, format=ext, setting=index, repeat=repeat, **row))
            args.output.write_text(json.dumps(data, indent=2) + "\n")
        part.update(1, "Completed workers", workers=len(cases), force=True)


if __name__ == "__main__":
    main()
