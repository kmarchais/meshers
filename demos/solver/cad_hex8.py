# Copyright (c) 2026 Kevin Marchais

"""Solve the frustum study with Q1 elasticity on VTKHDF readback (scikit-fem 12)."""

# ruff: file-ignore[private-member-access, import-private-name] - same CAD audit and elasticity controls as Tet4.
import importlib
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolated solver workers.
import sys
import tempfile
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np
from cad_tetrahedron import _energy_density
from convergence import _solve_dirichlet, exact
from skfem import Basis, ElementHex1, ElementVector, LinearForm, MeshHex, asm
from skfem.helpers import dot
from skfem.io.meshio import INV_HEX_MAPPING
from skfem.models.elasticity import linear_elasticity
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkFiltersVerdict import vtkMeshQuality
from vtkmodules.vtkIOHDF import vtkHDFReader

from tools import cad_corpus as audit
from tools.cad_tetrahedron import DISTANCE_MM, RELATIVE_ENERGY, RELATIVE_L2, worker_peak_bytes


def _read_grid(path: Path, *, quadratic: bool = False) -> tuple:
    reader = vtkHDFReader()
    reader.SetFileName(str(path))
    reader.Update()
    grid = reader.GetOutput()
    width, cell_type = (4, 9) if path.stem == "surface" else (8, 12)
    if quadratic:
        width, cell_type = (6, 22) if path.stem == "surface" else (10, 24)
    if not np.all(vtk_to_numpy(grid.GetCellTypesArray()) == cell_type):
        msg = "Unexpected VTK cell type"
        raise ValueError(msg)
    conn = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(-1, width).copy()
    name = "BoundaryTag" if path.stem == "surface" else "Volume"
    return (
        grid,
        vtk_to_numpy(grid.GetPoints().GetData()).copy(),
        conn,
        vtk_to_numpy(grid.GetCellData().GetArray(name)).copy(),
    )


def _shape_percentiles(volume_grid: object) -> list[float]:
    quality = vtkMeshQuality()
    quality.SetInputData(volume_grid)
    quality.SetHexQualityMeasureToScaledJacobian()
    quality.Update()
    scores = vtk_to_numpy(quality.GetOutput().GetCellData().GetArray("Quality"))
    return np.percentile(scores, [0, 5, 50, 100]).tolist()


def _measure(path: Path, size: float, route: str = "mapped") -> dict:  # ruff: ignore[too-many-locals] - timed assembly, solve and audit.
    importlib.import_module("meshers._cad_polyhedral")
    if route == "gmsh":
        from cad_gmsh_hex8 import generate  # ruff: ignore[import-outside-top-level] - optional route.
    start = perf_counter()
    mesh = (
        generate(path, size)
        if route == "gmsh"
        else meshers.generate_cad(path, method="mapped-hex8", size=size)
    )
    meshed = perf_counter()
    with tempfile.TemporaryDirectory() as folder:
        volume, surface = (Path(folder) / f"{stem}.vtkhdf" for stem in ("volume", "surface"))
        mesh.write_vtkhdf(volume)
        mesh.write_vtkhdf(surface, surface=True)
        volume_grid, points, cells, volumes = _read_grid(volume)
        _, surface_points, quads, tags = _read_grid(surface)
    np.testing.assert_array_equal(points, mesh.points)
    np.testing.assert_array_equal(points, surface_points)
    np.testing.assert_array_equal(cells, mesh.hexahedra)
    np.testing.assert_array_equal(quads, mesh.surface)
    np.testing.assert_array_equal(tags, mesh.boundary_tags)
    np.testing.assert_array_equal(np.unique(tags), np.arange(1, 7))
    np.testing.assert_allclose(volumes.sum(), mesh.diagnostics["cad_volume"], rtol=1e-7)
    points = (points - [10, -18, 120]) / 6
    topology = MeshHex(points.T, cells[:, INV_HEX_MAPPING[:8]].T)
    exterior = topology.facets[:, topology.boundary_facets()].T
    if sorted(map(tuple, np.sort(exterior))) != sorted(map(tuple, np.sort(quads))):
        msg = "Solver boundary disagrees with exported quads"
        raise ValueError(msg)
    element = ElementVector(ElementHex1())
    started = perf_counter()
    basis = Basis(topology, element, intorder=3)
    matrix = asm(linear_elasticity(1, 1), basis)

    @LinearForm
    def load(v: np.ndarray, w: dict) -> np.ndarray:
        return dot(exact(np.asarray(w["x"]).T)[2].T, v)

    rhs = asm(load, basis)
    assembled = perf_counter()
    u, free, iterations, residual = _solve_dirichlet(
        replace(mesh, points=points, surface=quads),
        matrix,
        rhs,
        affine=False,
    )
    solved = perf_counter()
    peak = worker_peak_bytes()
    check = Basis(topology, element, intorder=7)
    field = check.interpolate(u.ravel())
    value, gradient, _ = exact(np.moveaxis(np.asarray(check.global_coordinates()), 0, -1))
    diff = np.moveaxis(np.asarray(field), 0, -1) - value
    grad = np.moveaxis(field.grad, (0, 1), (-2, -1)) - gradient
    l2 = np.sqrt(np.sum((diff**2).sum(-1) * check.dx) / np.sum((value**2).sum(-1) * check.dx))
    energy = np.sqrt(
        np.sum(_energy_density(grad) * check.dx) / np.sum(_energy_density(gradient) * check.dx),
    )
    np.testing.assert_allclose(check.dx.sum(axis=1) * 6**3, volumes, rtol=1e-8)
    percentiles = _shape_percentiles(volume_grid)
    face_errors = []
    for tag, face in enumerate(audit.index_shapes(audit._read_shape(path), audit.TopAbs_FACE), 1):
        patch = quads[tags == tag]
        triangles = np.concatenate((patch[:, [0, 1, 2]], patch[:, [0, 2, 3]]))
        face_errors.append(audit._face_errors(audit.TopoDS.Face_s(face), surface_points, triangles))
    distance = max(max(row["cad_to_mesh_max_mm"], row["mesh_to_cad_max_mm"]) for row in face_errors)
    return {
        "route": route,
        "scaled_jacobian_p0_p5_p50_p100": percentiles,
        "worker_measure_seconds": perf_counter() - start,
        **{
            k: mesh.diagnostics[k]
            for k in ("repair", "face_map", "reversed_quads")
            if k in mesh.diagnostics
        },
        "export_readback_topology_seconds": started - meshed,
        "audit_seconds": perf_counter() - solved,
        "peak_worker_bytes": worker_peak_bytes(),
        "sampled_two_sided_mm": distance,
        "face_errors": face_errors,
        "fixture": path.name,
        "size_mm": size,
        "nodes": len(points),
        "hex8": len(cells),
        "free_dofs": free,
        "iterations": iterations,
        "residual": residual,
        "relative_l2": l2,
        "relative_energy": energy,
        "accepted": bool(
            distance <= DISTANCE_MM and l2 <= RELATIVE_L2 and energy <= RELATIVE_ENERGY,
        ),
        "mesh_seconds": meshed - start,
        "assembly_seconds": assembled - started,
        "solve_seconds": solved - assembled,
        "peak_through_solve_bytes": peak,
        "volume_mm3": volumes.sum(),
        "minimum_jacobian_bound": mesh.diagnostics["minimum_jacobian_bound"],
    }


if __name__ == "__main__":
    if sys.argv[1] == "--worker":
        Path(sys.argv[4]).write_text(
            json.dumps(_measure(Path(sys.argv[2]), float(sys.argv[3]), sys.argv[5])),
            encoding="utf-8",
        )
        sys.exit(0)
    from pueue_progress import Job

    from tools.cad_benchmark import THREADS, _configuration

    route = next(iter(sys.argv[2:]), "mapped")
    if route not in {"mapped", "gmsh"}:
        msg = f"Unknown route: {route}"
        raise ValueError(msg)
    folder = Path("benchmarks/cad/frustum")
    cases = {
        f"{name} {size} repeat {rep}": (folder / name, size, rep)
        for rep in range(1, 4)
        for name in ("frustum.step", "frustum.iges", "distorted.step")
        for size in (1.5, 1.0, 0.75, 0.6)
    }
    config = _configuration()
    output = {
        "configuration": {
            k: config[k] for k in ("utc", "hardware", "python", "versions", "thread_environment")
        },
        "runs": [],
    }
    output["configuration"]["versions"]["scikit-fem"] = __import__("skfem").__version__
    with Job(parts=list(cases)) as job:
        for label, (path, size, rep) in cases.items():
            with job.part(label):
                with tempfile.TemporaryDirectory() as folder_name:
                    result = Path(folder_name) / "row.json"
                    worker_start = perf_counter()
                    worker = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed local worker.
                        [
                            sys.executable,
                            __file__,
                            "--worker",
                            str(path),
                            str(size),
                            str(result),
                            route,
                        ],
                        check=False,
                        capture_output=True,
                        text=True,
                        env={**os.environ, **THREADS},
                    )
                    row = (
                        json.loads(result.read_text())
                        if worker.returncode == 0
                        else {
                            "fixture": path.name,
                            "size_mm": size,
                            "accepted": False,
                            "failure": worker.stderr.splitlines()[-1:] or worker.returncode,
                        }
                    )
                    row["fresh_process_seconds"] = perf_counter() - worker_start
                output["runs"].append({**row, "repeat": rep})
                Path(sys.argv[1]).write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
            job.result(label, accepted=int(row["accepted"]), cells=row.get("hex8", 0))
