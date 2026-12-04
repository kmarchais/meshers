# Copyright (c) 2026 Kevin Marchais

"""Compare curved ring-torus meshes against the manufactured elasticity solution."""

# ruff: file-ignore[import-private-name] - Compare the curved mesh with the reference Tet10 integration and solve.
import argparse
import json
import multiprocessing
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np
from cad_t20 import SCALE, field
from cad_torus import CASE, ROOT, seam_checks
from cad_tube_quadratic import (
    _TET_BARY,
    _TET_WEIGHTS,
    TET_EDGES,
    TRI_EDGES,
    _shape,
    _stiffness,
    gmsh_quadratic,
    quadratic_exterior,
)
from convergence import _solve_dirichlet
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
from pueue_progress import Job
from scipy.spatial import cKDTree

from demos.solver.solver_checks import require
from tools.cad_benchmark import _configuration, _digest
from tools.cad_corpus import MODELS, _wheel_files
from tools.cad_tetrahedron import worker_peak_bytes

DISTANCE_TOL_MM = 0.002
VOLUME_TOL = 0.01
ENERGY_TOL = 0.01


def distances(
    points: np.ndarray,
    faces: np.ndarray,
    major: float,
    minor: float,
) -> tuple[float, float]:
    """Return sampled mesh-to-torus and torus-to-mesh distance bounds."""
    bary = np.array([(i, j, 6 - i - j) for i in range(7) for j in range(7 - i)]) / 6
    value, _ = _shape(bary, TRI_EDGES)
    samples = value @ points[faces]
    x, y, z = samples.T
    forward = np.abs(np.hypot(np.hypot(x, y) - major, z) - minor).max()
    # Find witnesses on Tri6 patches for independent analytic angle samples.
    u, v = np.meshgrid(
        (np.arange(61) + 0.31) * 2 * np.pi / 61,
        (np.arange(23) + 0.17) * 2 * np.pi / 23,
    )
    rho = major + minor * np.cos(v)
    cad = np.stack((rho * np.cos(u), rho * np.sin(u), minor * np.sin(v)), axis=-1).reshape(-1, 3)
    return float(forward), reverse_distance(points, faces, bary, samples, cad)


def reverse_distance(
    points: np.ndarray,
    faces: np.ndarray,
    bary: np.ndarray,
    samples: np.ndarray,
    cad: np.ndarray,
) -> float:
    """Return a sampled upper bound using witnesses constrained to curved triangles."""
    _, nearest = cKDTree(samples.reshape(-1, 3)).query(cad, k=16)
    cad = np.repeat(cad, nearest.shape[1], axis=0)
    nearest = nearest.ravel()
    patches = points[faces[nearest // len(bary)]]
    b = bary[nearest % len(bary)].copy()
    for _ in range(5):
        val, grad = _shape(b, TRI_EDGES)
        residual = cad - np.einsum("ni,nij->nj", val, patches)
        jac = patches.transpose(0, 2, 1) @ grad
        step = np.linalg.pinv(jac) @ residual[:, :, None]
        b[:, 1:] += step[:, :, 0]
        b[:, 0] = 1 - b[:, 1:].sum(axis=1)
        np.maximum(b, 0, out=b)
        b /= b.sum(axis=1)[:, None]
    witness = np.einsum("ni,nij->nj", _shape(b, TRI_EDGES)[0], patches)
    return float(
        np.linalg.norm(cad - witness, axis=1).reshape(-1, 16).min(axis=1).max(),
    )


def evaluate(  # ruff: ignore[too-many-locals] - The two-sided distance, seams and volume use the same normalized torus.
    path: Path,
    holdout: bool,  # ruff: ignore[boolean-type-hint-positional-argument] - Preserve positional replay arguments.
    route: str,
    spacing: float,
    sag: float | None,
) -> dict[str, object]:
    """Return curved geometry errors, seam closure and elasticity measurements."""
    major, minor = (3.2, 0.7) if holdout else (1.0, 0.2)
    size = major * spacing
    start = perf_counter()
    if route == "revolution":
        mesh = meshers.generate_cad(
            path,
            method=route,
            order=2,
            size=size,
            chord_tolerance=sag * minor,
        )
        xyz, cells, skin, tags = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    else:
        xyz, cells, skin, tags = gmsh_quadratic(path, size)
    generation = perf_counter() - start
    if holdout:
        frame = gp_Ax2(gp_Pnt(3, 5, -12), gp_Dir(1, 2, -3))
        xyz = (xyz - frame.Location().Coord()) @ np.array([
            d.Coord() for d in (frame.XDirection(), frame.YDirection(), frame.Direction())
        ]).T
    faces, tags = quadratic_exterior(xyz, cells, skin, tags)
    require(set(tags) == {1}, "Expected the original single CAD wall tag")
    # Normalize each ring to the pinned seam-check geometry.
    rho = np.linalg.norm(xyz[:, :2], axis=1)
    normalized = xyz.copy()
    normalized[:, :2] *= ((1 + 0.2 * (rho - major) / minor) / rho)[:, None]
    normalized[:, 2] *= 0.2 / minor
    split = [[0, 3, 5], [1, 4, 3], [2, 5, 4], [3, 4, 5]]
    seams = seam_checks(normalized, faces[:, split].reshape(-1, 3))
    forward, reverse = distances(xyz, faces, major, minor)
    volume = 2 * np.pi**2 * major * minor**2
    norm = 2 * SCALE * np.sqrt(volume * (2 * (major**2 + 3 * minor**2 / 4) + minor**2 / 4))
    metrics = elasticity(xyz, cells, skin, tags, norm)
    energy = metrics["energy_error"]
    volume_error = abs(metrics["signed_solid_volume_mm3"] / volume - 1)
    accepted = (
        max(forward, reverse) <= DISTANCE_TOL_MM
        and volume_error <= VOLUME_TOL
        and energy <= ENERGY_TOL
        and all(s["closed"] for s in seams.values())
    )
    return dict(
        status="accepted" if accepted else "missed_target",
        seams=seams,
        **metrics,
        forward_mm=forward,
        reverse_upper_bound_mm=reverse,
        relative_volume_error=volume_error,
        generation_s=generation,
    )


def elasticity(  # ruff: ignore[too-many-locals] - Assembly and the independent error rule share the same curved element map.
    xyz: np.ndarray,
    cells: np.ndarray,
    skin: np.ndarray,
    tags: np.ndarray,
    norm: float,
) -> dict[str, float]:
    """Return manufactured-solution energy error, costs and curved cell diagnostics."""
    mesh = meshers.Mesh(xyz, cells, skin, tags, (), {})
    start = perf_counter()
    # E=2.5 and nu=1/4 give the reference Lamé parameters lambda=mu=1.
    matrix, geo = _stiffness(xyz, cells, young=2.5, poisson=0.25)
    shape, deriv = _shape(_TET_BARY, TET_EDGES)
    rhs = np.zeros_like(xyz)

    rule_weights = _TET_WEIGHTS / 6

    def quadrature(batch: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        x = xyz[batch]
        jac = np.einsum("tni,qnr->tqir", x - x[:, :1], deriv)
        return shape @ x, deriv @ np.linalg.inv(jac), np.linalg.det(jac) * rule_weights

    for batch in np.array_split(cells, (len(cells) + 127) // 128):
        _, _, weights = quadrature(batch)
        np.add.at(rhs[:, 0], batch, -10 * SCALE * (weights @ shape))
    assembled = perf_counter()
    u, free, iterations, residual = _solve_dirichlet(
        mesh,
        matrix,
        rhs.ravel(),
        affine=False,
        field=field,
    )
    solved = perf_counter()
    # Score the displacement with independent fourth-order Gauss integration
    # on each coordinate of a cube mapped into the reference tetrahedron.
    nodes, weights = np.polynomial.legendre.leggauss(4)
    a, b, c = np.meshgrid(*[(nodes + 1) / 2] * 3, indexing="ij")
    a, b, c = a.ravel(), b.ravel(), c.ravel()
    bary = np.column_stack(((1 - a) * (1 - b) * (1 - c), a, (1 - a) * b, (1 - a) * (1 - b) * c))
    rule_weights = (
        np.einsum("i,j,k->ijk", weights, weights, weights).ravel() * (1 - a) ** 2 * (1 - b) / 8
    )
    shape, deriv = _shape(bary, TET_EDGES)
    error = 0.0
    for batch in np.array_split(cells, (len(cells) + 127) // 128):
        points, grad, weights = quadrature(batch)
        delta = np.einsum("tna,tqnb->tqab", u[batch], grad) - field(points)[1]
        eps = (delta + delta.swapaxes(-1, -2)) / 2
        error += np.sum(
            weights * (np.trace(eps, axis1=-1, axis2=-2) ** 2 + 2 * (eps**2).sum(axis=(-1, -2))),
        )
    return dict(
        energy_error=float(np.sqrt(error) / norm),
        **geo,
        cells=len(cells),
        nodes=len(xyz),
        free_dofs=free,
        iterations=iterations,
        residual=residual,
        assembly_s=assembled - start,
        solve_s=solved - assembled,
        peak_rss_bytes=worker_peak_bytes(),
    )


def main() -> None:
    """Run curved torus trials on the reference and tilted solids."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    folder = ROOT / "benchmarks/cad/corpus"
    step = _wheel_files()[0][CASE]
    np.testing.assert_equal(_digest(step), MODELS[CASE])
    paths = [
        step,
        folder / "torus.iges",
        folder / "tilted-torus.step",
        folder / "tilted-torus.iges",
    ]
    result = {
        "configuration": _configuration(),
        "limits": {
            "distance_mm": DISTANCE_TOL_MM,
            "relative_volume": VOLUME_TOL,
            "relative_energy": ENERGY_TOL,
        },
        "inputs": {p.name: _digest(p) for p in paths},
        "runs": [],
    }
    for script in (
        "cad_torus_quadratic.py",
        "cad_tube_quadratic.py",
        "cad_torus.py",
        "cad_t20.py",
        "convergence.py",
    ):
        result["configuration"]["script_sha256"][f"demos/solver/{script}"] = _digest(
            ROOT / "demos/solver" / script,
        )
    cases = [
        (p, route, h, sag)
        for p in paths
        for route in ("revolution", "gmsh")
        for h, sag in (
            [(0.25, 0.04), (0.25, 0.01)]
            if route == "revolution"
            else [(h, None) for h in (0.25, 0.16, 0.10, 0.075)]
        )
    ]
    labels = [f"{p.name} {route} h/R={h} sag/r={sag}" for p, route, h, sag in cases]
    with Job(parts=labels) as job:
        for label, (path, route, h, sag) in zip(labels, cases, strict=True):
            with job.part(label) as part:
                part.update(0, "Generate, audit and solve", spacing=h, force=True)
                with multiprocessing.get_context("spawn").Pool(1) as pool:
                    try:
                        row = pool.apply_async(
                            evaluate,
                            (path, path.name.startswith("tilted"), route, h, sag),
                        ).get(240)
                    except Exception as exc:  # ruff: ignore[blind-except] - Retain every failed benchmark case in the output.
                        row = {"status": "failed", "reason": str(exc)}
                result["runs"].append(
                    dict(
                        input=path.name,
                        route=route,
                        spacing_over_major=h,
                        sag_over_minor=sag,
                        **row,
                    ),
                )
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
