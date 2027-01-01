# Copyright (c) 2027 Kevin Marchais

"""Run a host-owned Tet4 solve on an agent preview and its unchanged seed."""

from __future__ import annotations

import argparse
import json
import sys
from contextlib import redirect_stdout
from dataclasses import replace
from importlib import import_module
from itertools import combinations
from typing import TYPE_CHECKING

import meshers
import numpy as np
from meshers.agent import Session, bundle, register
from meshers.objectives import SolverObjective, snapshot_key
from solver_checks import MAX_RELATIVE_RESIDUAL, require

if TYPE_CHECKING:
    from meshers.agent import Host

POLICY = SolverObjective("MPa", 0.2, 14_000, 12_000, metric="volume_rms")
SHORTENING = 0.001
YOUNG = 1000.0
CROWN_HALF_WIDTH = 0.05


def gyroid(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Return one period shifted to keep the solid connected."""
    a, b, c = 2 * np.pi * (x + 0.25), 2 * np.pi * y, 2 * np.pi * z
    return np.sin(a) * np.cos(b) + np.sin(b) * np.cos(c) + np.sin(c) * np.cos(a)


def specimen(case: str) -> meshers.Mesh:
    """Return a unit cube, a through-hole or a graded gyroid, in mm.

    Raises:
        ValueError: Unknown case name.
    """
    if case == "gyroid":
        walls = {
            "upper": lambda x, y, z: gyroid(x, y, z) - (0.35 + 0.15 * x),
            "lower": lambda x, y, z: -gyroid(x, y, z) - (0.35 + 0.15 * x),
        }
        return meshers.generate_intersection(walls, cells=8, snap=0.2, optimize_passes=2)
    if case == "bore":
        return meshers.generate(
            lambda x, y, _z: 0.18 - np.sqrt((x - 0.5) ** 2 + (y - 0.5) ** 2),
            cells=10,
            optimize_passes=1,
        )
    if case == "patch":
        return meshers.generate(lambda x, _y, _z: x * 0 - 1, cells=4, optimize_passes=0)
    msg = f"Unknown specimen {case}"
    raise ValueError(msg)


def start(case: str) -> Session:
    """Return a session with locked exterior nodes and explicit wall tags."""
    mesh = specimen(case)
    if case == "gyroid":
        # The parameter map is the identity. Give each mask its own wall tag.
        np.testing.assert_array_equal(mesh.parameters, mesh.points)
        tags = mesh.boundary_tags.copy()
        for tag, name in enumerate(mesh.constraint_names, start=7):
            wall = mesh.constraint_face_mask(name)
            require(np.all(tags[wall] == 0), "ambiguous wall labels")
            tags[wall] = tag
        require(np.all(tags != 0), "untagged wall")
        require(not any(map(len, mesh.periodic_pairs)), "expected a nonperiodic cut")
        mesh = replace(
            mesh,
            boundary_tags=tags,
            constraint_face_tags=(7, 8),
            parameters=None,
            periodic_transforms=None,
        )
    data = bundle(mesh, "mm")
    data["locked"] = np.unique(mesh.surface).tolist()
    return Session(data)


def recovery(points: np.ndarray, cells: np.ndarray, stress: np.ndarray) -> np.ndarray:
    """Return the norm of the difference from a volume-weighted nodal recovery."""
    xyz = points[cells]
    weights = np.linalg.det(xyz[:, 1:] - xyz[:, :1])
    require(np.all(weights > 0), "nonpositive Tet4")
    nodal = np.zeros((len(points), 3, 3))
    total = np.zeros(len(points))
    for ids in cells.T:
        np.add.at(nodal, ids, stress * weights[:, None, None])
        np.add.at(total, ids, weights)
    nodal /= total[:, None, None]
    return np.linalg.norm(stress - nodal[cells].mean(axis=1), axis=(1, 2))


def _caps(snapshot: dict, points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    faces, tags = np.asarray(snapshot["faces"]), np.asarray(snapshot["tags"])
    left, right = (np.unique(faces[tags == tag]) for tag in (1, 2))
    np.testing.assert_array_equal(left, np.flatnonzero(points[:, 0] == 0))
    np.testing.assert_array_equal(right, np.flatnonzero(points[:, 0] == 1))
    return left, right


def _quadratic(points: np.ndarray, cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # Fedoo Tet10 order. Straight midsides keep the entire faceted boundary fixed.
    pairs = cells[:, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]].reshape(-1, 2)
    edges, ids = np.unique(np.sort(pairs, axis=1), axis=0, return_inverse=True)
    return np.vstack((points, points[edges].mean(axis=1))), np.column_stack(
        (cells, len(points) + ids.reshape(-1, 6)),
    )


def _response(snapshot: dict, case: str, backend: str, *, quadratic: bool) -> dict:
    fd = import_module("fedoo")
    points, cells = np.asarray(snapshot["points"]), np.asarray(snapshot["cells"])
    left, right = _caps(snapshot, points)
    if quadratic:
        points, cells = _quadratic(points, cells)
        left, right = (np.flatnonzero(points[:, 0] == x) for x in (0, 1))
    fd.ModelingSpace("3D")
    grid = fd.Mesh(points, cells, "tet10" if quadratic else "tet4")
    material = fd.constitutivelaw.ElasticIsotrop(YOUNG, 0.0 if case == "patch" else 0.3)
    assembly = fd.Assembly.create(
        fd.weakform.StressEquilibrium(material),
        grid,
        n_elm_gp=4 if quadratic else 1,
    )
    problem = fd.problem.Linear(assembly)
    for component in ("DispX", "DispY", "DispZ"):
        problem.bc.add("Dirichlet", left, component, 0.0)
        problem.bc.add("Dirichlet", right, component, -SHORTENING if component == "DispX" else 0.0)
    if backend == "fedoo-warp":
        problem.set_solver(import_module("fedoo_warp").solve, device="cuda:0", rtol=1e-11)
    else:
        require(backend == "fedoo", "unknown backend")
        problem.set_solver("direct_scipy")
    problem.solve()
    u = problem.get_disp().T
    stress = assembly.sv["Stress"].to_tensor().transpose(2, 0, 1)
    stress = stress.reshape(-1, len(cells), 3, 3).mean(axis=0)
    forces = (problem.get_A() @ u.T.ravel()).reshape(3, -1).T
    free = np.ones(len(points), dtype=bool)
    free[left] = free[right] = False
    load = -forces[right, 0].sum()
    require(load > 0, "missing compression reaction")
    residual = np.linalg.norm(forces[free]) / load
    np.testing.assert_allclose(load, forces[left, 0].sum(), rtol=1e-7)
    np.testing.assert_allclose(load * SHORTENING, np.sum(u * forces), rtol=1e-7)
    if case == "patch":
        np.testing.assert_allclose(u[:, 0], -SHORTENING * points[:, 0], atol=1e-11)
        np.testing.assert_allclose(stress[:, 0, 0], -YOUNG * SHORTENING, atol=1e-7)
    return {
        "stress": stress,
        "free_dofs": int(3 * free.sum()),
        "converged": bool(residual <= MAX_RELATIVE_RESIDUAL),
        "stiffness_N_per_mm": float(load / SHORTENING),
    }


def solve(snapshot: dict, *, case: str, backend: str, quadratic: bool = False) -> dict:
    """Return Tet4 estimates or a separate Tet10 reference on the same solid."""
    with redirect_stdout(sys.stderr):
        result = _response(snapshot, case, backend, quadratic=quadratic)
    points, cells = np.asarray(snapshot["points"]), np.asarray(snapshot["cells"])
    stress = result.pop("stress")
    if case == "bore":
        wall = np.asarray(snapshot["faces"])[np.asarray(snapshot["tags"]) == 0]
        crown = (np.isin(cells, wall).sum(axis=1) >= wall.shape[1]) & (
            np.abs(points[cells, 0].mean(axis=1) - 0.5) <= CROWN_HALF_WIDTH
        )
        xyz = points[cells[crown]]
        weights = np.linalg.det(xyz[:, 1:] - xyz[:, :1])
        result["crown_MPa"] = float(np.average(stress[crown, 0, 0], weights=weights))
    if not quadratic:
        result.update(
            snapshot_key=snapshot_key(snapshot),
            unit="MPa",
            errors=recovery(points, cells, stress),
        )
    return result


def longest(snapshot: dict) -> list[int]:
    """Return the longest edge whose endpoints are both interior nodes."""
    cells = np.asarray(snapshot["cells"])
    edges = cells[:, list(combinations(range(4), 2))].reshape(-1, 2)
    edges = edges[~np.isin(edges, snapshot["locked"]).any(axis=1)]
    delta = np.diff(np.asarray(snapshot["points"])[edges], axis=1)
    edge = edges[np.argmax(np.linalg.norm(delta, axis=2))]
    return np.asarray(snapshot["node_ids"])[edge].tolist()


def _seed(case: str, backend: str) -> Session:
    snapshot = start(case).call("snapshot")
    result = solve(snapshot, case=case, backend=backend)
    require(result["converged"], "seed did not converge")
    snapshot["fields"]["indicator"] = {"unit": "MPa", "values": result["errors"].tolist()}
    return Session(snapshot)


def register_exercise(host: Host, case: str, backend: str = "fedoo") -> Session:
    """Expose read-only previews and a seed indicator without revealing reference scores.

    Returns:
        The host session for evaluating the submitted proposal independently.
    """
    session = _seed(case, backend)
    snapshot = session.call("snapshot")

    def run(data: dict) -> dict:
        return solve(data, case=case, backend=backend)

    register(host, session, solve=run, objective=POLICY)

    def edges(cell_id: int) -> dict:
        """List the cell's edges with solver node IDs and lengths in mm.

        Returns:
            Edges with two unlocked endpoints on the read-only seed.
        """
        row = snapshot["cell_ids"].index(cell_id)
        nodes = snapshot["cells"][row]
        xyz = np.asarray(snapshot["points"])
        locked = set(snapshot["locked"])
        ids = snapshot["node_ids"]
        return {
            "edges": [
                {"nodes": [ids[i], ids[j]], "length": float(np.linalg.norm(xyz[i] - xyz[j]))}
                for i, j in combinations(nodes, 2)
                if ids[i] not in locked and ids[j] not in locked
            ],
        }

    host.add_tool(edges)
    return session


def exercise(
    case: str,
    backend: str,
    edge: list[int] | None = None,
    *,
    reference: bool = False,
) -> dict:
    """Return both Tet4 scores and optional gaps to the CPU Tet10 reference."""
    snapshot = _seed(case, backend).call("snapshot")
    request = {
        "operation": "split",
        "snapshot_key": snapshot_key(snapshot),
        "parameters": {"edges": [edge or longest(snapshot)], "max_cells": 128},
    }
    scores = []

    def evaluate(data: dict) -> dict:
        result = solve(data, case=case, backend=backend)
        scores.append({key: result[key] for key in quantities})
        return result

    quantities = ["stiffness_N_per_mm"]
    if case == "bore":
        quantities.append("crown_MPa")
    report = POLICY.replay(snapshot, request, evaluate)
    if reference:
        ref = solve(snapshot, case=case, backend="fedoo", quadratic=True)
        require(ref["converged"], "reference did not converge")
        report["tet10"] = ref
        for score in scores:
            score["relative_gap"] = {key: abs(score[key] / ref[key] - 1) for key in quantities}
    return {"request": request, "scores": scores, **report}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["patch", "bore", "gyroid"])
    parser.add_argument("--backend", choices=["fedoo", "fedoo-warp"], default="fedoo")
    parser.add_argument("--edge", nargs=2, type=int)
    parser.add_argument("--reference", action="store_true")
    args = parser.parse_args()
    output = exercise(args.case, args.backend, args.edge, reference=args.reference)
    sys.stdout.write(json.dumps(output, allow_nan=False, indent=2) + "\n")
