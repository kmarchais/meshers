# Copyright (c) 2026 Kevin Marchais
"""Elevate the audited partition fan and solve the t20 polynomial patch problem."""

# ruff: file-ignore[import-private-name] - Use the archived fan, native edge numbering and reference solver.
import argparse
import json
import multiprocessing
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import meshers
import numpy as np
from cad_t20 import CASE, ROOT, SCALE, TARGET, field, red_refine, reference_energy
from convergence import _solve_dirichlet
from meshers import _meshers
from pueue_progress import Job
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

from demos.solver import cad_tube_quadratic as tet
from demos.solver.solver_checks import require
from tools.cad_benchmark import FIXTURES, _configuration, _digest
from tools.cad_corpus import _wheel_files
from tools.cad_tetrahedron import worker_peak_bytes


def evaluate(archive_dir: Path, parent: dict, level: int) -> dict[str, object]:  # ruff: ignore[too-many-locals] - Time the archived fan from elevation through the same tagged Tet10 solve.
    """Return the quadratic patch error and boundary checks for an archived fan."""
    archive = archive_dir / parent["archive"]["name"]
    case = parent["case"]
    step = _wheel_files()[0][CASE] if case == CASE else FIXTURES / case
    require(
        (_digest(step), _digest(archive), parent["status"])
        == (
            parent["sha256"],
            parent["archive"]["sha256"],
            "ok",
        ),
        "Archive or CAD audit mismatch",
    )
    with np.load(archive) as data:
        arrays = tuple(data[key] for key in ("points", "tetrahedra", "surface", "boundary_tags"))
    center, _, norm = reference_energy(step)
    start = perf_counter()
    for _ in range(level):
        arrays = red_refine(arrays)
    xyz, cells, faces, tags = arrays
    topology = _meshers.edge_nodes(len(xyz), cells, faces)
    edges = topology["edges"]
    points = np.vstack((xyz, xyz[edges].mean(axis=1)))
    cells, faces = topology["tetrahedra"], topology["surface"]
    generated = perf_counter()
    skin, labels = tet.quadratic_exterior(points, cells, faces, tags)

    def tagged_faces(surface: np.ndarray, values: np.ndarray) -> list[tuple[int, ...]]:
        return sorted((*sorted(face), tag) for face, tag in zip(surface, values, strict=True))

    require(
        tagged_faces(skin, labels) == tagged_faces(faces, tags),
        "Solver boundary lost a tag or node",
    )
    mesh = meshers.Mesh(points - center, cells, skin, labels, (), {})
    assembling = perf_counter()
    matrix, shape = tet._stiffness(mesh.points, cells, young=2.5, poisson=0.25)  # ruff: ignore[private-member-access] - Use the archived fan, native edge numbering and reference solver.
    corners = mesh.points[cells[:, :4]]
    volumes = np.linalg.det(corners[:, 1:] - corners[:, :1]) / 6
    # Integrals of the affine Tet10 corner and edge basis functions.
    force = np.zeros_like(points)
    weights = np.array([-0.05] * 4 + [0.2] * 6)
    np.add.at(force[:, 0], cells, -10 * SCALE * volumes[:, None] * weights)
    assembled = perf_counter()
    u, free, iterations, residual = _solve_dirichlet(
        mesh,
        matrix,
        force.ravel(),
        affine=False,
        field=field,
    )
    solved = perf_counter()
    # The exact quadratic belongs to the FE space on each affine cell.
    delta = (u - field(mesh.points)[0]).ravel()
    error = float(np.sqrt(delta @ (matrix @ delta)) / norm)
    generation = parent["inspection_and_generation_seconds"]
    row = {
        "status": "accepted" if error <= TARGET else "missed_target",
        "archive_sha256": _digest(archive),
        "nodes": len(points),
        "tetrahedra": len(cells),
        "free_dofs": free,
        "cg_iterations": iterations,
        "relative_residual": residual,
        "relative_energy_error": error,
        "reference_energy_norm": norm,
        "dirichlet_nodes_per_tag": {
            int(t): len(np.unique(skin[labels == t])) for t in np.unique(labels)
        },
        "sampled_two_sided_max_mm": parent["sampled_two_sided_max_mm"],
        "relative_volume_error": parent["relative_volume_error"],
        "shape": shape,
        "generation_seconds": generation,
        "refine_and_elevate_seconds": generated - start,
        "tag_readback_and_setup_seconds": assembling - generated,
        "assembly_seconds": assembled - assembling,
        "solve_seconds": solved - assembled,
        "generation_through_solve_seconds": generation + solved - start,
        "worker_peak_bytes": worker_peak_bytes(),
        "archived_generation_and_audit_peak_bytes": parent["worker_peak_rss_bytes"],
    }
    with TemporaryDirectory() as folder:
        path = Path(folder) / "skin.vtkhdf"
        mesh.write_vtkhdf(path, surface=True)
        reader = vtkHDFReader()
        reader.SetFileName(str(path))
        reader.Update()
        grid = reader.GetOutput()
        read_faces = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(-1, 6)
        read_tags = vtk_to_numpy(grid.GetCellData().GetArray("BoundaryTag"))
        require(
            np.array_equal(read_faces, skin) and np.array_equal(read_tags, labels),
            "VTKHDF Tri6 readback differs from solver input",
        )
        row["verified_exported_tri6"] = len(read_tags)
    if case != CASE:
        try:
            row["tube_pressure"] = tet.solve_tube(points, cells, skin, labels)
        except ValueError as exc:
            row["tube_pressure"] = {"status": "failed", "reason": str(exc)}
    return row


def main() -> None:
    """Run the archived fan refinements and record their solver results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = json.loads((ROOT / "benchmarks/cad/partition/2026-12-01-replay.json").read_text())[
        "runs"
    ]
    result = {"configuration": _configuration(), "runs": []}
    result["configuration"]["script_sha256"]["demos/solver/cad_fan_tet10.py"] = _digest(
        Path(__file__),
    )
    cases = [(CASE, 3, 0), (CASE, 3, 1), ("tube.step", 4, 0)]
    labels = [f"{Path(c).stem} L{level}" for c, _, level in cases]
    with Job(parts=labels) as job:
        for (case, divisions, level), label in zip(cases, labels, strict=True):
            parent = next(r for r in rows if r["case"] == case and r["divisions"] == divisions)
            with job.part(label) as part:
                part.update(0, "Elevate and solve", level=level, force=True)
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row = pool.apply_async(evaluate, (args.archive_dir, parent, level)).get(120)
                except Exception as exc:  # ruff: ignore[blind-except] - Retain every failed benchmark case in the output.
                    row = {"status": "failed", "reason": repr(exc)}
                result["runs"].append(dict(case=case, red_level=level, **row))
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
