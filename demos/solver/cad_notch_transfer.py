# Copyright (c) 2026 Kevin Marchais
"""Replay cubic and stress-selected settings on transverse notch tension."""

from __future__ import annotations

import argparse
import importlib
import itertools
import json
import subprocess  # ruff: ignore[suspicious-subprocess-import] - Isolate solver measurements in fresh interpreters.
import sys
import tempfile
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

import cad_plate_bore as stress
import numpy as np
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from types import ModuleType

    from meshers import Mesh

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


def _gmsh_sizing(
    setting_row: tuple[str, float, float],
    matrix: np.ndarray,
    *,
    shape: str,
    extent_mm: float,
) -> Callable[[ModuleType], None] | None:
    route, size, setting = setting_row
    if route not in {"gmsh-local", "gmsh-field", "gmsh-field-hxt"}:
        return None

    def prepare(gmsh: ModuleType) -> None:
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
                tag,
                "F",
                f"{setting}+({size}-{setting})*Min(1,Max(0,{distance}/{extent_mm}))",
            )
            field.setAsBackgroundMesh(tag)
            return

        def local_size(_dim: int, _tag: int, x: float, y: float, z: float, _lc: float) -> float:
            lx, ly, _ = matrix[:, :3] @ [x, y, z] + matrix[:, 3]
            distance = max(
                0,
                np.hypot(lx - 4, ly - (3 if shape == "bore" else 0)) - plate.RADIUS,
            )
            return setting + (size - setting) * min(1, distance / extent_mm)

        gmsh.model.mesh.setSizeCallback(local_size)

    return prepare


def _generate(  # ruff: ignore[too-many-arguments] - Forward the frozen sizing, transformation and element options to both backends.
    path: Path,
    setting_row: tuple[str, float, float],
    matrix: np.ndarray,
    *,
    shape: str,
    extent_mm: float,
    order: int,
    rim_growth: float | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    route, size, setting = setting_row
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
            np.testing.assert_equal(m.diagnostics["layers"], setting)
        return m.points, m.tetrahedra, m.surface, m.boundary_tags
    sizing = _gmsh_sizing(setting_row, matrix, shape=shape, extent_mm=extent_mm)
    if order == 1:
        return cad._gmsh_arrays(  # ruff: ignore[private-member-access] - Use the benchmark importer and its pinned Gmsh options.
            importlib.import_module("gmsh"),
            path,
            size,
            "gmsh-hxt" if route.endswith("-hxt") else "gmsh-delaunay",
            import_options=plate.IMPORT_OPTIONS,
            prepare=sizing,
        )
    return stress.tet.gmsh_quadratic(
        path,
        size,
        import_options=plate.IMPORT_OPTIONS,
        prepare=sizing,
    )


def _read_skin(mesh: Mesh) -> tuple[np.ndarray, np.ndarray]:
    faces, tags = mesh.surface, mesh.boundary_tags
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
        return read_faces.copy(), read_tags.copy()


def measure(  # ruff: ignore[too-many-arguments, too-many-locals] - The transfer worker records the mesh generation and full pipeline times.
    shape: str,
    ext: str,
    index: int,
    holdout: Path,
    *,
    settings: Sequence[tuple[str, float, float]] = SETTINGS,
    solve: Callable[..., dict] = stress.solve_mesh,
    extent_mm: float = plate.RADIUS,
    order: int = 2,
    rim_growth: float | None = None,
    edit: Callable[[Mesh, list], Mesh] | None = None,
) -> dict:
    """Replay a notch or bore setting in the specimen coordinate system.

    Returns:
        Solver measurements with fixture digest and pipeline time.
    """
    stem = "notch" if shape == "original" else "rotated-notch"
    if shape == "bore":
        stem = "plate"
    path = (holdout if shape == "holdout" else cad.FIXTURES) / f"{stem}.{ext}"
    digest = cad._digest(path)  # ruff: ignore[private-member-access] - Match the benchmark fixture and script digests.
    if shape != "holdout":
        np.testing.assert_equal(digest, cad._hashes()[path.name])  # ruff: ignore[private-member-access] - Verify the release fixture manifest.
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
        supports.append(plate._support(face).Transformed(inverse))  # ruff: ignore[private-member-access] - Recover CAD support in the fixture's face order.
        xs = [
            plate.BRep_Tool.Pnt_s(plate.TopoDS.Vertex_s(v)).Transformed(inverse).X()
            for v in plate.index_shapes(face, plate.TopAbs_VERTEX)
        ]
        bounds[tag] = min(xs), max(xs)
    before = perf_counter()
    xyz, cells, faces, tags = _generate(
        path,
        settings[index],
        matrix,
        shape=shape,
        extent_mm=extent_mm,
        order=order,
        rim_growth=rim_growth,
    )
    generation = perf_counter() - before
    xyz = xyz @ matrix[:, :3].T + matrix[:, 3]
    if order == 1:
        faces, tags = stress.tet.linear._exterior(cells, faces, tags)  # ruff: ignore[private-member-access] - Preserve the linear solver's exterior orientation.
    else:
        faces, tags = stress.tet.quadratic_exterior(xyz, cells, faces, tags)
    mesh = plate.meshers.Mesh(xyz, cells, faces, tags, (), {})
    if edit is not None:
        edit_start = perf_counter()
        mesh = edit(mesh, supports)
        repair = perf_counter() - edit_start
        xyz, cells = mesh.points, mesh.tetrahedra
        faces, tags = mesh.surface, mesh.boundary_tags
        stress.tet.linear._exterior(cells, faces, tags)  # ruff: ignore[private-member-access] - Audit the edited Tet4 skin before export.
    np.testing.assert_array_equal(np.unique(tags), np.arange(1, 8 if shape == "bore" else 9))
    read_faces, read_tags = _read_skin(mesh)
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
    if edit is not None:
        row["repair_s"] = repair
        row["edit"] = mesh.diagnostics
    if solve is stress.solve_mesh:
        reference = BORE_REFERENCE if shape == "bore" else REFERENCE
        stress._assess(row, json.loads(reference.read_text())["reference"])  # ruff: ignore[private-member-access] - Apply the original stress reference budget.
    return dict(sha256=digest, **row)


def main() -> None:
    """Run the transfer settings on the release and holdout exchanges."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", nargs=3)
    args = parser.parse_args()
    if args.case:
        shape, ext, index = args.case
        args.output.write_text(json.dumps(measure(shape, ext, int(index), args.holdout)))
        return
    config = cad._configuration()  # ruff: ignore[private-member-access] - Record the common CAD benchmark configuration.
    for key in ("gmsh_algorithm_3d", "gmsh_sweep"):
        config.pop(key)
    config["gmsh_options"].update(
        plate.IMPORT_OPTIONS,
        **{"Mesh.Algorithm3D": 1, "Mesh.ElementOrder": 2},
    )
    data = {
        "configuration": config,
        "settings": SETTINGS,
        "reference": json.loads(REFERENCE.read_text())["reference"],
        "runs": [],
    }
    cases = list(
        itertools.product(
            range(1, 4),
            ("original", "release", "holdout"),
            ("step", "iges"),
            range(len(SETTINGS)),
        ),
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
            proc = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - Run this script with the current interpreter and an argument vector.
                [sys.executable, __file__, args.holdout, out, "--case", shape, ext, str(index)],
                check=False,
                capture_output=True,
                text=True,
            )
            row = (
                json.loads(out.read_text())
                if proc.returncode == 0
                else {"status": "failed", "error": proc.stderr.splitlines()[-1:] or proc.returncode}
            )
            data["runs"].append(dict(shape=shape, format=ext, setting=index, repeat=repeat, **row))
            args.output.write_text(json.dumps(data, indent=2) + "\n")
        part.update(1, "Completed workers", workers=len(cases), force=True)


if __name__ == "__main__":
    main()
