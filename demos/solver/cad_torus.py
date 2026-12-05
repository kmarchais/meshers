# Copyright (c) 2026 Kevin Marchais

"""Measure manufactured Tet4 elasticity on the Gmsh wheel's toroidal solid."""

# ruff: file-ignore[import-private-name] - Use the same CAD audit, Gmsh controls and reference solve as the t20 study.
import argparse
import json
import multiprocessing
import time
from multiprocessing.pool import Pool
from pathlib import Path

import gmsh
import meshers
import numpy as np
from cad_t20 import ROOT, SCALE, field
from convergence import ElementQuadrature, _solve_dirichlet
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from pueue_progress import Job

from demos.solver.solver_checks import require
from tools.cad_benchmark import _configuration, _digest, _gmsh_arrays
from tools.cad_corpus import MODELS, _audit, _inspect, _wheel_files
from tools.cad_reference.exchange import read_solid
from tools.cad_tetrahedron import worker_peak_bytes

CASE = "examples/api/step_header_data.stp"
SEAM_TOL_MM = 1e-8
MIN_LOOP_NODES = 3
TARGET = 0.10


def reference(path: Path) -> dict[str, float]:
    # For a uniform circular disk revolved about z, the measure includes radius rho.
    """Return analytic and CAD-derived reference energy norms for the circular torus."""
    radius, tube = 1.0, 0.2
    volume = 2 * np.pi**2 * radius * tube**2
    xx = volume * (radius**2 + 3 * tube**2 / 4) / 2
    zz = volume * tube**2 / 4
    norm = 2 * SCALE * np.sqrt(4 * xx + zz)
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(read_solid(path)[0], props, Eps=1e-10, OnlyClosed=True)
    inertia = props.MatrixOfInertia()
    diagonal = np.array([inertia.Value(i, i) for i in (1, 2, 3)])
    moments = diagonal.sum() / 2 - diagonal
    np.testing.assert_allclose(props.CentreOfMass().Coord(), 0, atol=1e-8)
    np.testing.assert_allclose([props.Mass(), *moments], [volume, xx, xx, zz], rtol=1e-7)
    return {
        "analytic_energy_norm": norm,
        "occ_energy_norm": 2 * SCALE * np.sqrt(moments @ [3, 1, 1]),
    }


def seam_checks(points: np.ndarray, skin: np.ndarray) -> dict[str, dict[str, int | bool]]:
    """Return node counts, missing edges and closure on both toroidal seams."""
    edges = {
        tuple(edge) for edge in np.sort(skin[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    }
    x, y, z = points.T
    rho = np.hypot(x, y)
    checks = {}
    for name, distance, angle in (
        ("outer_equator", np.hypot(rho - 1.2, z), np.arctan2(y, x)),
        ("positive_x_meridian", np.hypot(np.hypot(x - 1, z) - 0.2, y), np.arctan2(z, x - 1)),
    ):
        nodes = np.intersect1d(skin, np.flatnonzero(distance < SEAM_TOL_MM))
        ordered = nodes[np.argsort(angle[nodes])]
        missing = sum(
            tuple(sorted((a, b))) not in edges
            for a, b in zip(ordered, np.roll(ordered, 1), strict=True)
        )
        checks[name] = {
            "nodes": len(nodes),
            "missing_edges": missing,
            "closed": len(nodes) >= MIN_LOOP_NODES and missing == 0,
        }
    return checks


def evaluate(  # ruff: ignore[too-many-locals] - Measure both boundary traces and the energy error on the same generated mesh.
    path: Path,
    route: str,
    divisions: int,
    chord: float | None,
    curvature: int,
) -> dict[str, object]:
    """Return geometry, seam and elasticity errors for one torus mesh."""
    cad = _inspect(path)
    ref = reference(path)
    size = 2.4 / divisions
    start = time.perf_counter()
    if route == "meshers-revolution":
        generated = meshers.generate_cad(
            path,
            size=size,
            method="revolution",
            chord_tolerance=chord,
        )
        arrays = generated.points, generated.tetrahedra, generated.surface, generated.boundary_tags
    else:
        arrays = _gmsh_arrays(gmsh, path, size, route, curvature_segments=curvature)
    generation = time.perf_counter() - start
    audit = _audit(path, cad, arrays)
    seams = seam_checks(arrays[0], arrays[2])
    row = {"reference": ref, "geometry": audit, "seams": seams, "generation_seconds": generation}
    if audit["status"] == "invalid_mesh":
        return dict(row, status="invalid_mesh", peak_rss_bytes=worker_peak_bytes())
    mesh = meshers.Mesh(*arrays, (), {})
    # The nodal trace on a flat Tri3 interpolates the quadratic boundary value.
    triangles = mesh.points[mesh.surface]
    trace_error = SCALE * (np.sum(triangles.var(axis=1), axis=1))
    centers = triangles.mean(axis=1)
    rho = np.hypot(centers[:, 0], centers[:, 1])
    tube_distance = np.hypot(rho - 1, centers[:, 2])
    projected_rho = 1 + 0.2 * (rho - 1) / tube_distance
    projected_z = 0.2 * centers[:, 2] / tube_distance
    trace_on_cad = SCALE * (projected_rho**2 + projected_z**2)
    projected_trace_error = np.abs(SCALE * (triangles**2).sum(axis=2).mean(axis=1) - trace_on_cad)
    start = time.perf_counter()
    q = ElementQuadrature.from_mesh(mesh, affine=False, field=field)
    matrix, rhs = q.assemble()
    assembled = time.perf_counter()
    u, free, iterations, residual = _solve_dirichlet(mesh, matrix, rhs, affine=False, field=field)
    solved = time.perf_counter()
    error = q.errors(u)["energy_error"] / ref["analytic_energy_norm"]
    return dict(
        row,
        relative_energy_error=error,
        free_dofs=free,
        cg_iterations=iterations,
        relative_residual=residual,
        assembly_seconds=assembled - start,
        solve_seconds=solved - assembled,
        peak_rss_bytes=worker_peak_bytes(),
        max_projected_centroid_trace_error_mm=float(projected_trace_error.max()),
        max_centroid_trace_error_mm=float(trace_error.max()),
        status="accepted"
        if audit["status"] == "ok" and all(v["closed"] for v in seams.values()) and error <= TARGET
        else "missed_target",
    )


def _run_worker(
    pool: Pool,
    setting: tuple[Path, str, int, float | None, int],
) -> dict:
    try:
        return pool.apply_async(
            evaluate,
            setting,
        ).get(240)
    except Exception as exc:  # ruff: ignore[blind-except] - Retain every failed benchmark case in the output.
        return {"status": "failed", "reason": f"{type(exc).__name__}: {exc}"}


def _run_case(
    job: Job,
    case: tuple[str, str, Path, str, int, float | None, int, int],
    phases: tuple[str, ...],
    result: dict,
    output: Path,
) -> None:
    label, fmt, path, route, d, chord, curvature, repeat = case
    with job.part(label) as part:
        part.update(0, "Spawn worker", divisions=d, force=True)
        start = time.perf_counter()
        with multiprocessing.get_context("spawn").Pool(1) as pool:
            for phase in phases:
                row = _run_worker(pool, (path, route, d, chord, curvature))
                result["runs"].append(
                    dict(
                        format=fmt,
                        route=route,
                        divisions=d,
                        size_mm=2.4 / d,
                        chord_tolerance_mm=chord,
                        curvature_segments=curvature,
                        repeat=repeat,
                        phase=phase,
                        wall_seconds=time.perf_counter() - start,
                        **row,
                    ),
                )
                output.write_text(
                    json.dumps(result, indent=2, allow_nan=False) + "\n",
                    encoding="utf-8",
                )
                if row["status"] == "failed":
                    break
                part.update(0.5, "Repeat in worker", divisions=d)
                start = time.perf_counter()
        job.result(label, accepted=int(row["status"] == "accepted"))


def main() -> None:
    """Run the STEP and IGES torus trials and write each result."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--curvature", action="store_true")
    args = parser.parse_args()
    step = _wheel_files()[0][CASE]
    require(_digest(step) == MODELS[CASE], "Unexpected wheel STEP digest")
    result = {
        "configuration": _configuration(),
        "relative_energy_limit": TARGET,
        "inputs": {},
        "runs": [],
    }
    for source in (
        "demos/solver/cad_torus.py",
        "demos/solver/cad_t20.py",
        "demos/solver/convergence.py",
        "tools/cad_corpus.py",
    ):
        result["configuration"]["script_sha256"][source] = _digest(ROOT / source)
    iges = ROOT / "benchmarks/cad/corpus/torus.iges"
    require(
        _digest(iges) == "9f0a63ae06ee4a558b5d0bf558798d72f39764bc9ff4b06ed30d85b94e1333f2",
        "Unexpected IGES digest",
    )
    if args.curvature:
        settings = [
            ("meshers-revolution", d, chord, 0)
            for d, chord in ((8, 0.002), (10, 0.0015), (12, 0.0015), (12, 0.001))
        ] + [
            (route, 10, None, n)
            for route in ("gmsh-delaunay", "gmsh-hxt")
            for n in (20, 22, 24, 26)
        ]
    else:
        settings = [
            (route, d, None, 0)
            for route, sizes in (("meshers-revolution", (12, 16)), ("gmsh-delaunay", (32, 48)))
            for d in sizes
        ]
    cases = []
    for fmt, path in (("STEP", step), ("IGES", iges)):
        result["inputs"][fmt] = {"sha256": _digest(path), "cad": _inspect(path)}
        for repeat in range(1, 4 if args.curvature else 2):
            for route, d, chord, curvature in settings:
                label = f"{fmt} {route} d={d} chord={chord} curvature={curvature} #{repeat}"
                cases.append((label, fmt, path, route, d, chord, curvature, repeat))
    phases = ("cold", "warm") if args.curvature else ("cold",)
    with Job(parts=[case[0] for case in cases]) as job:
        for case in cases:
            _run_case(job, case, phases, result, args.output)


if __name__ == "__main__":
    main()
