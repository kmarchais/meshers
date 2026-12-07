# Copyright (c) 2026 Kevin Marchais

"""Replay frozen pressure systems and time SuperLU orderings on identical inputs."""

from __future__ import annotations

import hashlib
import json
from functools import partial
from pathlib import Path
from statistics import median
from time import perf_counter
from typing import TYPE_CHECKING
from unittest.mock import patch

import cad_sleeve_local as local
import cad_sleeve_pressure as pressure
import cad_tube_quadratic as tube
import meshers
import numpy as np
from pueue_progress import Job, Part
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import splu, spsolve

from demos.solver.solver_checks import require
from tools.benchmark_hardware import hardware_snapshot

if TYPE_CHECKING:
    from collections.abc import Callable

    from scipy.sparse import csr_matrix

CORPUS = Path("benchmarks/cad/corpus")
TRAINING_CASES = 2
RESIDUAL_LIMIT = 1e-10

ARCHIVE = CORPUS / "2026-12-01-sleeve-local.json"


def measure(
    k: csr_matrix,
    f: np.ndarray,
    reference: np.ndarray,
    ordering: str,
) -> dict[str, object]:
    """Return factorization and solve measurements for one sparse ordering."""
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
    require(residual < RESIDUAL_LIMIT, "SuperLU residual exceeds tolerance")
    return {
        "ordering": ordering,
        "prepare_s": ready - start,
        "factor_s": factored - ready,
        "solve_s": done - factored,
        "total_s": done - start,
        "factor_nnz": lu.L.nnz + lu.U.nnz,
        "residual": residual,
        "compliance": float(f @ u),
    }


def _compare(
    k: csr_matrix,
    f: np.ndarray,
    *,
    orders: list[str],
    rows: list[dict],
    part: Part,
) -> np.ndarray:
    reference = spsolve(k, f)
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


def _compare_sleeve(
    k: csr_matrix,
    f: np.ndarray,
    *,
    orders: list[str],
    case: dict,
    part: Part,
) -> np.ndarray:
    case["matrix_nnz"] = k.nnz
    case["matrix_sha256"] = hashlib.sha256(
        k.indptr.tobytes() + k.indices.tobytes() + k.data.tobytes() + f.tobytes(),
    ).hexdigest()
    return _compare(k, f, orders=orders, rows=case["runs"], part=part)


def _replay_tube(
    k: csr_matrix,
    f: np.ndarray,
    *,
    compare: Callable[[csr_matrix, np.ndarray], np.ndarray],
    **_kwargs: object,
) -> tuple[np.ndarray, int]:
    return compare(k, f), 0


def main() -> None:
    """Compare sparse orderings and freeze one per generator."""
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
    result = {
        "hardware": hardware_snapshot(),
        "archive_sha256": hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
        "cases": [],
        "frozen": {},
    }
    with Job(parts=[name + route for name, route in cases]) as job:
        for i, (name, route) in enumerate(cases):
            key = route.split("-")[0]
            sizes = archive["frozen"][key]
            orders = (
                ["COLAMD", "MMD_AT_PLUS_A", "RCM"]
                if i < TRAINING_CASES
                else list(dict.fromkeys(["COLAMD", result["frozen"][key]]))
            )
            rows = []
            with job.part(name + route) as part:
                case = {"input": name, "route": route, "runs": rows}
                compare = partial(_compare_sleeve, orders=orders, case=case, part=part)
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
                    np.testing.assert_equal(row[field], old[field], err_msg=field)
                    case[field] = row[field]
                np.testing.assert_allclose(row["compliance"], old["compliance"], rtol=1e-10)
                result["cases"].append(case)
                if i < TRAINING_CASES:
                    result["frozen"][key] = min(
                        orders,
                        key=lambda o: median(r["total_s"] for r in rows if r["ordering"] == o),
                    )
            (CORPUS / "2026-12-01-sleeve-ordering.json").write_text(
                json.dumps(result, indent=2) + "\n",
            )


def tube_validation() -> None:
    """Apply the frozen ordering to the independent sliding-cap Lamé problem."""
    output = CORPUS / "2026-12-01-sleeve-ordering.json"
    result = json.loads(output.read_text())
    cases = []
    with Job(parts=["annular", "gmsh"]) as job:
        for route, key in [("annular", "revolution"), ("gmsh", "gmsh")]:
            with job.part(route) as part:
                if route == "annular":
                    mesh = meshers.generate_cad(
                        tube.cad_benchmark.FIXTURES / "tube.step",
                        size=1,
                        method=route,
                        order=2,
                    )
                    arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
                else:
                    arrays = tube.gmsh_tube(1, file_format="step")
                rows = []

                orders = ["COLAMD", result["frozen"][key]]
                compare = partial(_compare, orders=orders, rows=rows, part=part)
                replay = partial(_replay_tube, compare=compare)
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
                    ),
                )
    result["tube"] = cases
    output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--tube"]:
        tube_validation()
    else:
        main()
