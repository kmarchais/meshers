# Copyright (c) 2026 Kevin Marchais

"""Check local Tet4 edits on the manufactured elasticity cube."""

import json
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import numpy as np
from convergence import ElementQuadrature, _solve_dirichlet, exact, specimen  # ruff: ignore[import-private-name] - Use the original solver and boundary settings.
from meshers import Mesh
from meshers.agent import Session, bundle
from scipy.spatial import cKDTree
from solver_checks import AFFINE_ENERGY_ATOL, require

BOX = [[0.25] * 3, [0.75] * 3]
PROBE_TOLERANCE = 1e-10


def solve(data: dict, *, affine: bool = False) -> dict:
    """Read the candidate as the solver would and measure fixed physical probes.

    Returns:
        Discretization errors, cost and solve diagnostics.
    """
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "model.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        saved = json.loads(path.read_text(encoding="utf-8"))
    mesh = Mesh(
        np.array(saved["points"]),
        np.array(saved["cells"]),
        np.array(saved["faces"]),
        np.array(saved["tags"], dtype=np.uint32),
        tuple(map(np.array, saved["pairs"])),
        {},
    )
    start = perf_counter()
    q = ElementQuadrature.from_mesh(mesh, affine=affine)
    k, rhs = q.assemble()
    assembled = perf_counter()
    u, dofs, iterations, residual = _solve_dirichlet(mesh, k, rhs, affine=affine)
    end = perf_counter()
    return {
        **q.errors(u),
        "probe_rms": _probe_error(q, u, affine=affine),
        "dofs": dofs,
        "cells": len(mesh.tetrahedra),
        "iterations": iterations,
        "residual": residual,
        "assembly_s": assembled - start,
        "solve_s": end - assembled,
    }


def _probe_error(q: ElementQuadrature, u: np.ndarray, *, affine: bool) -> float:
    """Evaluate the same physical points even when local connectivity changes.

    Returns:
        Root mean squared displacement error at the probes.
    """
    mesh = q.mesh
    xyz = np.random.default_rng(42).uniform(*BOX, size=(256, 3))
    p = mesh.points[mesh.tetrahedra]
    ids = cKDTree(p.mean(axis=1)).query(xyz, k=min(64, len(p)))[1]
    delta = xyz[:, None, :] - p[ids, 0]
    bary = np.einsum("nkia,nka->nki", q.gradients[ids], delta)
    bary[:, :, 0] += 1
    best = bary.min(axis=2).argmax(axis=1)
    rows = np.arange(len(xyz))
    w = bary[rows, best]
    require(w.min() >= -PROBE_TOLERANCE, "unlocated local probe")
    nodal = u[mesh.tetrahedra[ids[rows, best]]]
    diff = np.einsum("ni,nia->na", w, nodal) - exact(xyz, affine=affine)[0]
    return float(np.sqrt(np.mean(np.sum(diff**2, axis=1))))


def compare() -> dict:
    """Bound the local edit to 64 new nodes and compare with uniform refinement.

    Returns:
        Float64 results for the same body force, material and Dirichlet data.
    """
    base = bundle(specimen("cube", 6), "unit")
    session = Session(base)
    start = perf_counter()
    preview = session.call(
        "repair",
        options={
            "objective": "size",
            "target": 0.04,
            "region": {"bounds": BOX, "rings": 1},
            "max_cells": 2000,
            "max_edits": 64,
            "search_budget": 0,
        },
    )
    session.call("apply", proposal=preview["proposal"], accept_partial=True)
    elapsed = perf_counter() - start
    changed = session.call("snapshot")
    original = solve(base)
    local = solve(changed)
    affine = solve(changed, affine=True)
    require(affine["energy_error"] < AFFINE_ENERGY_ATOL, "affine patch failed")
    require(local["energy_error"] < original["energy_error"], "energy norm regressed")
    require(local["probe_rms"] < original["probe_rms"], "local solution regressed")
    return {
        "original": original,
        "local": local,
        "repair_s": elapsed,
        "uniform": solve(bundle(specimen("cube", 9), "unit")),
        "affine": affine,
        "proposal": preview,
    }


if __name__ == "__main__":
    sys.stdout.write(json.dumps(compare()) + "\n")
