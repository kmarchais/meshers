# Copyright (c) 2026 Kevin Marchais

"""Compare tagged CAD Tet4 meshes on pinned parts and a common elasticity solution."""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolated mesher workers.
import sys
import tempfile
from dataclasses import replace
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

import meshers
import numpy as np
from cad_cubic import field, integrals
from convergence import ElementQuadrature, _solve_dirichlet  # ruff: ignore[import-private-name] - shared cubic solver.
from pueue_progress import Job
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

from benchmarks.cad.metrics import _percentiles, triangle_quality  # ruff: ignore[import-private-name] - shared CAD metrics.
from tools import cad_benchmark as benchmark
from tools.cad_benchmark import _configuration, _digest, _gmsh_arrays  # ruff: ignore[import-private-name] - shared CAD controls.
from tools.cad_corpus import (
    RELATIVE_DISTANCE_LIMIT,
    RELATIVE_VOLUME_LIMIT,
    _audit,  # ruff: ignore[import-private-name] - established geometry audit.
    _inspect,  # ruff: ignore[import-private-name] - established exchange inventory.
)
from tools.cad_partition import _face_adjacency  # ruff: ignore[import-private-name] - source CAD edge labels.
from tools.cad_tetrahedron import worker_peak_bytes

if TYPE_CHECKING:
    from types import ModuleType

    from meshers.cad import CadMethod

MAX_RELATIVE_ENERGY = 0.1
LIGAMENT_ENERGY_LIMIT = 0.02
LIGAMENT_STRESS_LIMIT = 0.12
TIMEOUT_S = 120
CAD_EXPORTS = {".iges", ".step", ".stp", ".igs"}


def _skin_metrics(  # ruff: ignore[too-many-locals] - shell and feature geometry.
    points: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
) -> dict:
    """Measure closed skin components and the shapes of triangles touching CAD edges.

    Returns:
        Signed shell volumes in decreasing order, edge pair counts, and MMG quantiles.

    Raises:
        ValueError: Skin edges fail their incidence check.
    """
    used, skin = np.unique(faces, return_inverse=True)
    skin = skin.reshape(faces.shape)
    directed = skin[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
    a, b = directed.T
    adjacency = coo_array((np.ones(len(a)), (a, b)), shape=(len(used), len(used))).tocsr()
    count, shell = connected_components(adjacency, directed=False)
    nodes = points[faces] - points[used].mean(axis=0)
    signed = np.linalg.det(nodes) / 6
    volumes = np.bincount(shell[skin[:, 0]], weights=signed, minlength=count)
    edge_order = np.lexsort(np.sort(directed, axis=1).T)
    ordered = np.sort(directed[edge_order], axis=1)
    if len(ordered) % 2 or not np.array_equal(ordered[::2], ordered[1::2]):
        msg = "Skin edges do not pair"
        raise ValueError(msg)
    owners = edge_order.reshape(-1, 2) // 3
    pairs = np.sort(tags[owners], axis=1)
    different = pairs[:, 0] != pairs[:, 1]
    on_feature = np.zeros(len(used), dtype=bool)
    on_feature[ordered[::2][different]] = True
    scores = triangle_quality(points[faces])
    touches = on_feature[skin].any(axis=1)
    return {
        "skin_signed_shell_volumes_mm3": sorted(volumes.tolist(), reverse=True),
        "feature_tag_pairs": np.unique(pairs[different], axis=0).tolist(),
        "tri_mmg": _percentiles(scores),
        "feature_tri_mmg": _percentiles(scores[touches]) if touches.any() else None,
    }


def _read_back(
    mesh: meshers.Mesh,
) -> tuple[np.ndarray, np.ndarray]:
    """Recover the exact connectivity and face labels read by a VTKHDF consumer.

    Returns:
        The original boundary triangles and tags after round trip.
    """
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "skin.vtkhdf"
        mesh.write_vtkhdf(path, surface=True)
        reader = vtkHDFReader()
        reader.SetFileName(str(path))
        reader.Update()
        grid = reader.GetOutput()
        np.testing.assert_array_equal(vtk_to_numpy(grid.GetPoints().GetData()), mesh.points)
        faces = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(mesh.surface.shape)
        tags = vtk_to_numpy(grid.GetCellData().GetArray("BoundaryTag"))
        np.testing.assert_array_equal(faces, mesh.surface)
        np.testing.assert_array_equal(tags, mesh.boundary_tags)
        for key, expected in (
            ("ParameterCoordinates", mesh.parameters),
            ("SurfaceConstraints", mesh.constraint_masks),
        ):
            if expected is not None:
                np.testing.assert_array_equal(
                    vtk_to_numpy(grid.GetPointData().GetArray(key)),
                    expected,
                )
        return faces.copy(), tags.copy()


def _quadratic_space(mesh: meshers.Mesh) -> meshers.Mesh:
    # Give both Tet4 meshers the same straight-sided quadratic displacement space.
    from cad_tube_quadratic import quadratic_exterior  # ruff: ignore[import-outside-top-level] - optional comparison.
    from meshers import _meshers  # ruff: ignore[import-outside-top-level,import-private-name] - shared edge numbering.

    topology = _meshers.edge_nodes(len(mesh.points), mesh.tetrahedra, mesh.surface)
    points = np.vstack((mesh.points, mesh.points[topology["edges"]].mean(axis=1)))
    cells = topology["tetrahedra"]
    faces, tags = quadratic_exterior(points, cells, topology["surface"], mesh.boundary_tags)
    masks = None
    if mesh.constraint_masks is not None:
        masks = np.zeros(len(points), dtype=mesh.constraint_masks.dtype)
        masks[: len(mesh.points)] = mesh.constraint_masks
        # Constraint bits on physical fields can differ from the trimmed CAD face tags.
        support_bits = np.bitwise_and.reduce(mesh.constraint_masks[faces[:, :3]], axis=1)
        np.bitwise_or.at(
            masks,
            faces[:, 3:].ravel(),
            np.repeat(support_bits, 3),
        )
    parameters = mesh.parameters
    if parameters is not None:
        parameters = np.vstack((parameters, parameters[topology["edges"]].mean(axis=1)))
    enriched = replace(
        mesh,
        points=points,
        tetrahedra=cells,
        surface=faces,
        boundary_tags=tags,
        constraint_masks=masks,
        parameters=parameters,
    )
    _read_back(enriched)
    return enriched


def _fea(mesh: meshers.Mesh, center: np.ndarray, *, quadratic: bool = False) -> dict:
    extra = {}
    if quadratic:
        start = perf_counter()
        mesh = _quadratic_space(mesh)
        extra.update(
            enrichment_and_readback_s=perf_counter() - start,
            quadratic_nodes=len(mesh.points),
        )
    # Shifting the origin leaves the same physical field on both exchange files.
    local = meshers.Mesh(
        mesh.points - center,
        mesh.tetrahedra,
        mesh.surface,
        mesh.boundary_tags,
        (),
        {},
    )
    start = perf_counter()
    if quadratic:
        from cad_tube_quadratic import _stiffness  # ruff: ignore[import-outside-top-level,import-private-name] - same certified Tet10 integration as the CAD cubic study.

        matrix, shape = _stiffness(
            local.points,
            local.tetrahedra,
            young=2.5,
            poisson=0.25,
            mixed=True,
        )
        extra.update(shape)
        rhs = integrals(local)
    else:
        matrix, rhs = ElementQuadrature.from_mesh(local, affine=False, field=field).assemble()
    assembled = perf_counter()
    u, free, iterations, residual = _solve_dirichlet(local, matrix, rhs, affine=False, field=field)
    solved = perf_counter()
    return {
        **extra,
        **integrals(local, u),
        "free_dofs": free,
        "iterations": iterations,
        "relative_residual": residual,
        "assembly_s": assembled - start,
        "solve_s": solved - assembled,
    }


def _run_mesh(path: Path, case: dict, size: float) -> tuple[meshers.Mesh, float]:
    gmsh = importlib.import_module("gmsh")
    route = case["route"]
    start = perf_counter()
    if route == "adapt-seed":
        from cad_feature_remesh import adapt_seed  # ruff: ignore[import-outside-top-level] - saved mesh benchmark.

        return adapt_seed(path, case), perf_counter() - start
    if route in {"hxt-then-adapt", "implicit-cross-bores-then-adapt"}:
        from cad_feature_remesh import adapt_mesh  # ruff: ignore[import-outside-top-level] - include fresh CAD seed generation in the benchmark.

        seed_route = "gmsh-hxt" if route == "hxt-then-adapt" else "implicit-cross-bores"
        seed, seed_seconds = _run_mesh(path, {**case, "route": seed_route}, size)
        adapted = adapt_mesh(path, case, seed)
        adapted.diagnostics["seed_generation_s"] = seed_seconds
        return adapted, perf_counter() - start
    if route in {"implicit-cross-bores", "implicit-shell"}:
        from cad_feature_remesh import implicit_cross_bores, implicit_shell  # ruff: ignore[import-outside-top-level] - known physical fields.

        build = implicit_shell if route == "implicit-shell" else implicit_cross_bores
        return build(path, case["cells"]), perf_counter() - start
    if "corner_grade" in case:
        from cad_corner_conduction import grade_corner  # ruff: ignore[import-outside-top-level] - square-sector study.

        parent = case.copy()
        power = parent.pop("corner_grade")
        mesh, _ = _run_mesh(path, parent, size)
        return grade_corner(mesh, power), perf_counter() - start
    if route in {"gmsh-hxt", "gmsh-sweep"}:

        def prepare(gmsh_model: ModuleType) -> None:
            if "corner_size_mm" in case:
                fine = case["corner_size_mm"]
                field = gmsh_model.model.mesh.field
                tag = field.add("MathEval")
                expression = (
                    f"{fine}+{case['corner_growth']}*Sqrt(x*x+y*y)"
                    if "corner_growth" in case
                    else f"{fine}+({size}-{fine})*Sqrt(Max(Abs(x),Abs(y))/4)"
                )
                field.setString(tag, "F", expression)
                field.setAsBackgroundMesh(tag)
                gmsh_model.option.setNumber("Mesh.MeshSizeMin", fine)
            if "wall_size_mm" in case:
                # Grow spacing from both bore walls in the actual specimen frame.
                from cad_bore_ligament import CENTERS, RADII  # ruff: ignore[import-outside-top-level] - this load alone.

                wall = case["wall_size_mm"]
                width = case["transition_mm"]
                a, b = [
                    f"(Sqrt((x-{x})^2+(y-{y})^2)-{r})"
                    for (x, y), r in zip(CENTERS, RADII, strict=True)
                ]
                field = gmsh_model.model.mesh.field
                tag = field.add("MathEval")
                field.setString(
                    tag,
                    "F",
                    f"{wall}+({size}-{wall})*Min(1,Max(0,Min({a},{b})/{width}))",
                )
                field.setAsBackgroundMesh(tag)
                gmsh_model.option.setNumber("Mesh.MeshSizeMin", wall)

        arrays = _gmsh_arrays(
            gmsh,
            path,
            size,
            route,
            repair={} if case.get("sew") else None,
            curvature_segments=case.get("curvature_segments", 0),
            prepare=prepare,
            sweep=(case["sweep_height_mm"], case["axial_layers"])
            if route == "gmsh-sweep"
            else None,
        )
        return meshers.Mesh(*arrays, (), {}), perf_counter() - start
    method: CadMethod = route
    mesh = meshers.generate_cad(path, method=method, size=size, **case.get("options", {}))
    if not isinstance(mesh, meshers.Mesh):
        msg = "The corpus comparison expects tetrahedra"
        raise TypeError(msg)
    return mesh, perf_counter() - start


def _solve_case(
    case: dict,
    mesh: meshers.Mesh,
    faces: np.ndarray,
    tags: np.ndarray,
    reference: Path | None,
) -> tuple[dict, bool]:
    if "corner_angle_deg" in case:
        from cad_corner_conduction import solve_corner  # ruff: ignore[import-outside-top-level] - scalar thermal load.

        fea = solve_corner(mesh, case["corner_angle_deg"])
        return fea, fea["relative_energy_error"] > case["energy_limit"]
    if case["elasticity"] != "ligament":
        fea = _fea(mesh, np.array(case["center_mm"]), quadratic=case.get("quadratic_space", False))
        return fea, fea["relative_energy_error"] > case.get("energy_limit", MAX_RELATIVE_ENERGY)
    from cad_bore_ligament import solve  # ruff: ignore[import-outside-top-level] - independent physical load.

    if case.get("quadratic_space"):
        msg = "The ligament stress solver requires Tet4 elements"
        raise ValueError(msg)
    if reference is None:
        msg = "The ligament load needs --ligament-reference"
        raise ValueError(msg)
    fea = solve(mesh.points, mesh.tetrahedra, faces, tags, reference)
    return fea, (
        fea["relative_energy_error"] > case.get("energy_limit", LIGAMENT_ENERGY_LIMIT)
        or fea["bridge_stress_rms"] > case.get("ligament_stress_limit", LIGAMENT_STRESS_LIMIT)
    )


def _check_geometry(  # ruff: ignore[too-many-arguments,too-many-positional-arguments] - independent CAD and solver-read skin.
    path: Path,
    cad: dict,
    mesh: meshers.Mesh,
    faces: np.ndarray,
    tags: np.ndarray,
    case: dict,
) -> dict:
    geometry = _audit(path, cad, (mesh.points, mesh.tetrahedra, faces, tags))
    if geometry["status"] == "invalid_mesh":
        return geometry
    geometry.update(_skin_metrics(mesh.points, faces, tags))
    adjacency = _face_adjacency(path, faces, tags, allow_cavities=True)
    geometry["face_adjacency"] = adjacency
    if not adjacency["match"]:
        geometry["status"] = "invalid_feature_adjacency"
    shells = geometry["skin_signed_shell_volumes_mm3"]
    if len(shells) != cad["shells"] or shells[0] <= 0 or any(v >= 0 for v in shells[1:]):
        geometry["status"] = "invalid_shell_orientation"
    expected_volumes = case.get("expected_shell_volumes_mm3")
    if expected_volumes and geometry["status"] == "ok":
        error = abs(np.array(shells) / sorted(expected_volumes, reverse=True) - 1)
        geometry["relative_shell_volume_errors"] = error.tolist()
        if error.max() > RELATIVE_VOLUME_LIMIT:
            geometry["status"] = "outside_shell_volume_tolerance"
    return geometry


def _worker(  # ruff: ignore[complex-structure] - retain each independent CAD and solver outcome.
    case: dict,
    root: Path,
    ligament_reference: Path | None,
) -> dict:
    path = root / case["input"]
    if path.suffix.lower() not in CAD_EXPORTS or _digest(path) != case["sha256"]:
        msg = "Benchmark expected the pinned CAD exchange file"
        raise ValueError(msg)
    cad = _inspect(path, allow_cavities=True)
    if not cad["eligible"] or cad["faces"] != case.get("expected_faces", cad["faces"]):
        return {"status": "ineligible_reference", "cad": cad}
    size = case.get("size_mm", cad["max_extent_mm"] / case.get("divisions", 16))
    start = perf_counter()
    try:
        mesh, generation = _run_mesh(path, case, size)
    except (ValueError, meshers.MeshingError) as error:
        return {
            "status": "rejected",
            "reason": str(error).replace(str(path), path.name),
            "cad": cad,
        }
    faces, tags = _read_back(mesh)
    geometry = _check_geometry(path, cad, mesh, faces, tags, case)
    distance_limit = case.get("distance_limit_mm", RELATIVE_DISTANCE_LIMIT * cad["max_extent_mm"])
    if geometry["status"] == "ok" and geometry["sampled_two_sided_max_mm"] > distance_limit:
        geometry["status"] = "outside_feature_tolerance"
    if geometry["status"] == "ok" and (
        {"face_area_limit", "thickness_tolerance_mm", "cross_seam_limit_mm"} & case.keys()
    ):
        from cad_feature_remesh import check_features  # ruff: ignore[import-outside-top-level] - per-trim and crossing-curve gates.

        check_features(path, mesh, case, geometry)
    checked = perf_counter()
    row = {
        "status": geometry["status"],
        "cad": cad,
        "geometry": geometry,
        "size_mm": size,
        "distance_limit_mm": distance_limit,
        "generation_s": generation,
        "mesh_audit_s": checked - start - generation,
        "peak_bytes": worker_peak_bytes(),
        "solver_readback": True,
    }
    if case["route"] in {"adapt-seed", "hxt-then-adapt", "implicit-cross-bores-then-adapt"}:
        row["adaptation"] = {
            key: value
            for key, value in mesh.diagnostics.items()
            if isinstance(value, (int, float, str)) and np.isscalar(value)
        }
    if geometry["status"] == "ok" and (case.get("elasticity") or "corner_angle_deg" in case):
        try:
            row["fea"], missed = _solve_case(case, mesh, faces, tags, ligament_reference)
        except ValueError as error:
            row["status"] = "solver_failed"
            row["reason"] = str(error)
        else:
            if missed:
                row["status"] = "missed_fea_target"
    row["pipeline_s"] = perf_counter() - start
    row["peak_bytes"] = worker_peak_bytes()
    return row


def _isolated(
    args: argparse.Namespace,
    index: int,
    output: Path,
    case: dict,
) -> dict:
    command = [
        sys.executable,
        __file__,
        args.plan,
        output,
        "--worker",
        str(index),
    ]
    if args.phase:
        command.extend(["--phase", args.phase])
    if args.ligament_reference:
        command.extend(["--ligament-reference", args.ligament_reference])
    try:
        process = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed local worker.
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=TIMEOUT_S,
        )
    except subprocess.TimeoutExpired:
        return {"status": "timeout", "timeout_s": TIMEOUT_S}
    if process.returncode == 0:
        return json.loads(output.read_text(encoding="utf-8"))
    lines = process.stderr.strip().splitlines()
    reason = (
        lines[-1]
        .replace(str(benchmark.ROOT / case["input"]), Path(case["input"]).name)
        .replace(str(Path.home()), "<home>")
        .replace(str(output.parent), "<worker>")
        if lines
        else "Native mesher exited"
    )
    return {"status": "worker_failed", "reason": reason, "returncode": process.returncode}


def main() -> None:
    """Run each requested CAD observation, keeping failures and settings alongside results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--phase")
    parser.add_argument("--ligament-reference", type=Path)
    parser.add_argument("--worker", type=int)
    args = parser.parse_args()
    plan = json.loads(args.plan.read_text(encoding="utf-8"))
    expected_reference = plan.get("reference_sha256")
    if args.phase:
        plan = plan["studies"][args.phase]
    cases = plan["cases"]
    requested_cases = [cases[args.worker]] if args.worker is not None else cases
    reference = {}
    if any(case.get("elasticity") == "ligament" for case in requested_cases):
        if args.ligament_reference is None:
            parser.error("the ligament load needs --ligament-reference")
        digest = _digest(args.ligament_reference)
        if expected_reference is not None and digest != expected_reference:
            parser.error("the ligament reference SHA-256 disagrees with the archive")
        reference["reference_sha256"] = digest
    if args.worker is not None:
        row = _worker(cases[args.worker], benchmark.ROOT, args.ligament_reference)
        row.update(reference)
        args.output.write_text(json.dumps(row, allow_nan=False), encoding="utf-8")
        return
    config = _configuration()
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config["script_sha256"]["demos/solver/cad_generalization.py"] = _digest(
        Path(__file__),
    )
    for filename in ("cad_corner_conduction.py", "cad_feature_remesh.py", "cad_ported_shell.py"):
        config["script_sha256"][f"demos/solver/{filename}"] = _digest(
            Path(__file__).with_name(filename),
        )
    config["versions"]["scipy"] = importlib.metadata.version("scipy")
    data = {"configuration": config, "cases": cases, "runs": [], **reference}
    names = [f"{i + 1} {Path(c['input']).name} {c['route']}" for i, c in enumerate(cases)]
    scratch = args.output.with_suffix(".tmp")
    with Job(parts=names) as job, tempfile.TemporaryDirectory() as folder:
        output = Path(folder) / "result.json"
        for index, (case, name) in enumerate(zip(cases, names, strict=True)):
            with job.part(name) as part:
                part.update(0, name, size=case.get("size_mm", 0), force=True)
                row = _isolated(args, index, output, case)
                data["runs"].append(row)
                scratch.write_text(json.dumps(data, allow_nan=False), encoding="utf-8")
                scratch.replace(args.output)
                count = row.get("geometry", {}).get("tetrahedra", 0)
                part.update(1, str(row["status"]), tetrahedra=count, force=True)
                job.result(name, tetrahedra=count, status=row["status"])
        job.update(1, "CAD comparisons recorded", runs=len(cases), force=True)


if __name__ == "__main__":
    main()
