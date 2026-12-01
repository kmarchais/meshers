"""Replay frozen pressure systems and time SuperLU orderings on identical inputs."""

import hashlib
import json
from pathlib import Path
from statistics import median
from time import perf_counter
from unittest.mock import patch

import numpy as np
from pueue_progress import Job
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import splu, spsolve

import cad_sleeve_local as local
import cad_sleeve_pressure as pressure
from tools.benchmark_hardware import hardware_snapshot

CORPUS = Path("benchmarks/cad/corpus")
ARCHIVE = CORPUS / "2026-12-01-sleeve-local.json"


def measure(k, f, reference, ordering):
    start = perf_counter()
    if ordering == "RCM":
        perm = reverse_cuthill_mckee(k, symmetric_mode=True)
        a = k[perm][:, perm].tocsc()
        rhs = f[perm]
    else:
        a, rhs = k.tocsc(), f
    ready = perf_counter()
    # SuperLU includes its internal column ordering in factor_s.
    lu = splu(a, permc_spec="NATURAL" if ordering == "RCM" else ordering)
    factored = perf_counter()
    u = lu.solve(rhs)
    if ordering == "RCM":
        u[perm] = u.copy()
    done = perf_counter()
    residual = float(np.linalg.norm(k @ u - f) / np.linalg.norm(f))
    np.testing.assert_allclose(u, reference, atol=1e-10, rtol=1e-10)
    assert residual < 1e-10
    return dict(
        ordering=ordering,
        prepare_s=ready - start,
        factor_s=factored - ready,
        solve_s=done - factored,
        total_s=done - start,
        factor_nnz=lu.L.nnz + lu.U.nnz,
        residual=residual,
        compliance=float(f @ u),
    )


def main():
    archive = json.loads(ARCHIVE.read_text())
    cases = [
        (name, route)
        for name in (
            "stepped-sleeve.step",
            "oblique-stepped-sleeve.step",
            "oblique-stepped-sleeve.iges",
        )
        for route in ("revolution", "gmsh-sewn" if name.endswith("iges") else "gmsh")
    ]
    result = dict(
        hardware=hardware_snapshot(),
        archive_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
        cases=[],
        frozen={},
    )
    with Job(parts=[name + route for name, route in cases]) as job:
        for i, (name, route) in enumerate(cases):
            key = route.split("-")[0]
            sizes = archive["frozen"][key]
            orders = (
                ["COLAMD", "MMD_AT_PLUS_A", "RCM"]
                if i < 2
                else list(dict.fromkeys(["COLAMD", result["frozen"][key]]))
            )
            rows = []
            with job.part(name + route) as part:

                def compare(k, f):
                    reference = spsolve(k, f)
                    case["matrix_nnz"] = k.nnz
                    case["matrix_sha256"] = hashlib.sha256(
                        k.indptr.tobytes() + k.indices.tobytes() + k.data.tobytes() + f.tobytes()
                    ).hexdigest()
                    for repeat in range(3):
                        for j in range(len(orders)):
                            order = orders[(repeat + j) % len(orders)]
                            part.update(
                                (repeat + j / len(orders)) / 3,
                                order,
                                repeat=repeat + 1,
                                dofs=len(f),
                                force=True,
                            )
                            rows.append(measure(k, f, reference, order))
                    return reference

                case = dict(input=name, route=route, runs=rows)
                with patch.object(pressure, "spsolve", compare):
                    row = local.trial(CORPUS / name, route, *sizes, archive["zone"])
                old = next(
                    r
                    for r in archive["runs"]
                    if r["input"] == name
                    and r["route"] == route
                    and [r["size"], r["fine"]] == sizes
                )
                for field in (
                    "status",
                    "matched_faces",
                    "bore_tag",
                    "base_tag",
                    "bore_faces",
                    "free_dofs",
                    "cells",
                    "nodes",
                ):
                    assert row[field] == old[field], field
                    case[field] = row[field]
                np.testing.assert_allclose(row["compliance"], old["compliance"], rtol=1e-10)
                result["cases"].append(case)
                if i < 2:
                    result["frozen"][key] = min(
                        orders,
                        key=lambda o: median(r["total_s"] for r in rows if r["ordering"] == o),
                    )
            (CORPUS / "2026-12-01-sleeve-ordering.json").write_text(
                json.dumps(result, indent=2) + "\n"
            )


def tube_validation():
    """Apply the frozen ordering to the independent sliding-cap Lamé problem."""
    import meshers
    import cad_tube_quadratic as tube

    output = CORPUS / "2026-12-01-sleeve-ordering.json"
    result = json.loads(output.read_text())
    cases = []
    with Job(parts=["annular", "gmsh"]) as job:
        for route, key in [("annular", "revolution"), ("gmsh", "gmsh")]:
            with job.part(route) as part:
                if route == "annular":
                    mesh = meshers.generate_cad(
                        tube.cad_benchmark.FIXTURES / "tube.step", size=1, method=route, order=2
                    )
                    arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
                else:
                    arrays = tube.gmsh_tube(1, file_format="step")
                rows = []

                def replay(k, f, **kwargs):
                    reference = spsolve(k, f)
                    orders = ["COLAMD", result["frozen"][key]]
                    for repeat in range(3):
                        for j in range(2):
                            order = orders[(repeat + j) % 2]
                            part.update(
                                (repeat + j / 2) / 3,
                                order,
                                repeat=repeat + 1,
                                dofs=len(f),
                                force=True,
                            )
                            rows.append(measure(k, f, reference, order))
                    return reference, 0

                with patch.object(tube.linear, "cg", replay):
                    metrics = tube.solve_tube(*arrays)
                cases.append(
                    dict(
                        route=route,
                        size_mm=1,
                        runs=rows,
                        **{
                            k: metrics[k]
                            for k in (
                                "free_dofs",
                                "accepted",
                                "boundary_tags",
                                "relative_error",
                                "absolute_residual_n",
                                "pressure_work_error_mm3",
                            )
                        },
                    )
                )
    result["tube"] = cases
    output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--tube"]:
        tube_validation()
    else:
        main()
