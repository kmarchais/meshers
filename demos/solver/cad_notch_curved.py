# Copyright (c) 2026 Kevin Marchais
"""Measure curved Tet10 on the affine notch study's manufactured load."""

from __future__ import annotations

import argparse
import json
import multiprocessing
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import TYPE_CHECKING

import meshers
import numpy as np
from cad_cubic import S, _solve_dirichlet, field, reference_energy, signatures, tet  # ruff: ignore[import-private-name] - Use the manufactured-load solver and its boundary audit.
from cad_notch_fidelity import LIMIT, TARGET, configuration, size_face
from pueue_progress import Job
from scipy.spatial.transform import Rotation
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

from benchmarks.cad.metrics import _reverse_distance  # ruff: ignore[import-private-name] - Use the benchmark CAD-to-skin distance metric.
from tools.cad_benchmark import FIXTURES, _digest, _hashes  # ruff: ignore[import-private-name] - Match the benchmark fixture and script digests.
from tools.cad_tetrahedron import worker_peak_bytes

if TYPE_CHECKING:
    from collections.abc import Callable

    from scipy.sparse import csr_matrix

NOTCH_CENTER_X = 4
NOTCH_RADIUS = 1.5
Z_AXIS = 2
MID_HEIGHT = 2
PLANE_ATOL = 1e-6
MIN_SAMPLE_LEVEL = 16
DISTANCE_CHANGE_MM = 0.00025
QUADRATURE_LIMIT = 1e-4


def rotation(path: Path) -> np.ndarray:
    """Recover the fixture rotation from its exchange filename.

    Returns:
        Rotation matrix mapping specimen axes into world coordinates.
    """
    axis = np.array([1.0, 2.0, 3.0])
    angle = 0.63 if path.stem.startswith("rotated") else 0
    return Rotation.from_rotvec(angle * axis / np.linalg.norm(axis)).as_matrix()


def reference(
    path: Path,
    center: np.ndarray,
    frame: np.ndarray | None = None,
    height: float = 4,
) -> float:
    """Integrate the exact energy over the box minus its cylindrical notch.

    Returns:
        Reference energy norm of the manufactured field.
    """
    # Independent rectangular and polar tensor-product integration on the CAD solid.
    x, w = np.polynomial.legendre.leggauss(16)
    a, b, c = np.meshgrid((x + 1) / 2, (x + 1) / 2, (x + 1) / 2, indexing="ij")
    weights = np.einsum("i,j,k->ijk", w, w, w) / 8
    direction = (rotation(path) if frame is None else frame)[0]

    def density(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
        return 27 * S**2 * (direction[0] * x + direction[1] * y + direction[2] * z - center[0]) ** 4

    box = 96 * height * density(12 * a, 8 * b, height * c)
    hole = (
        2.25
        * height
        * np.pi
        * a
        * density(4 + 1.5 * a * np.cos(np.pi * b), 1.5 * a * np.sin(np.pi * b), height * c)
    )
    return float(np.sqrt(np.sum(weights * (box - hole))))


def rule(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Map tensor-product Gauss points onto a tetrahedron.

    Returns:
        Barycentric points and normalized integration weights.
    """
    x, w = np.polynomial.legendre.leggauss(n)
    a, b, c = np.meshgrid((x + 1) / 2, (x + 1) / 2, (x + 1) / 2, indexing="ij")
    bary = np.stack(((1 - a) * (1 - b) * (1 - c), a, (1 - a) * b, (1 - a) * (1 - b) * c), axis=-1)
    weights = np.einsum("i,j,k->ijk", w, w, w) * 0.75 * (1 - a) ** 2 * (1 - b)
    return bary.reshape(-1, 4), weights.ravel()


def integrate(
    mesh: meshers.Mesh,
    quadrature: tuple[np.ndarray, np.ndarray],
    displacement: np.ndarray | None = None,
) -> np.ndarray | float:
    """Integrate the manufactured body force or the displacement error.

    Returns:
        Assembled load vector when displacement is omitted, or the energy norm of the error.
    """
    bary, weights = quadrature
    basis, deriv = tet._shape(bary, tet.TET_EDGES)  # ruff: ignore[private-member-access] - Use the solver's quadratic basis and node ordering.
    rhs = np.zeros_like(mesh.points)
    energy = 0.0
    for batch in np.array_split(mesh.tetrahedra, (len(mesh.tetrahedra) + 15) // 16):
        xyz = mesh.points[batch]
        x = xyz[:, :, 0] @ basis.T
        jac = np.einsum("tni,qnr->tqir", xyz - xyz[:, :1], deriv)
        volume = np.linalg.det(jac) * weights / 6
        if displacement is None:
            np.add.at(rhs[:, 0], batch, (-18 * S * x * volume) @ basis)
        else:
            grad = deriv @ np.linalg.inv(jac)
            delta = np.einsum("tna,tqnb->tqab", displacement[batch], grad)
            delta[:, :, 0, 0] -= 3 * S * x**2
            strain = (delta + delta.swapaxes(-1, -2)) / 2
            energy += np.sum(
                volume
                * (2 * (strain**2).sum(axis=(-1, -2)) + strain.trace(axis1=-1, axis2=-2) ** 2),
            )
    return rhs.ravel() if displacement is None else float(np.sqrt(energy))


def _face_samples(
    p: np.ndarray,
    center: np.ndarray,
    line: np.ndarray,
    rim: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Project skin samples onto the CAD face and place probes on its trim.

    Returns:
        Nearest points and independent CAD probe locations.
    """
    extent = np.array([12.0, 8.0, 4.0])
    plane = np.flatnonzero(np.minimum(abs(center), abs(center - extent)) < PLANE_ATOL)
    if not len(plane):
        ang = np.arctan2(np.maximum(0, p[:, 1]), p[:, 0] - 4)
        near = np.column_stack((
            4 + 1.5 * np.cos(ang),
            1.5 * np.sin(ang),
            np.clip(p[:, 2], 0, 4),
        ))
        probes = rim.reshape(-1, 3)
    else:
        (axis,) = plane
        lo, hi = np.zeros(3), extent.copy()
        if axis == 1 and center[1] < PLANE_ATOL:
            if center[0] < NOTCH_CENTER_X:
                hi[0] = 2.5
            else:
                lo[0] = 5.5
        hi[axis] = lo[axis] = round(center[axis])
        near = np.clip(p, lo, hi)
        axes = [np.unique(low + (high - low) * line) for low, high in zip(lo, hi, strict=True)]
        probes = np.stack(np.meshgrid(*axes), axis=-1).reshape(-1, 3)
        if axis == Z_AXIS:
            r = np.linalg.norm(near[:, :2] - [4, 0], axis=1)
            mask = r < NOTCH_RADIUS
            near[mask, :2] = [4, 0] + (near[mask, :2] - [4, 0]) * 1.5 / r[mask, None]
            probes = probes[np.linalg.norm(probes[:, :2] - [4, 0], axis=1) >= NOTCH_RADIUS]
            probes = np.vstack((probes, rim[0 if center[2] < MID_HEIGHT else -1]))
    return near, probes


def _triangle_grid(n: int) -> tuple[np.ndarray, np.ndarray]:
    ij = [(i, j) for i in range(n + 1) for j in range(n + 1 - i)]
    index = {p: k for k, p in enumerate(ij)}
    tris = []
    for i, j in ij:
        if i + j < n:
            tris.append([index[i, j], index[i + 1, j], index[i, j + 1]])
        if i + j < n - 1:
            tris.append([index[i + 1, j], index[i + 1, j + 1], index[i, j + 1]])
    uv = np.array(ij) / n
    basis, _ = tet._shape(np.column_stack((uv, 1 - uv.sum(1))), tet.TRI_EDGES)  # ruff: ignore[private-member-access] - Use the solver's quadratic basis and node ordering.
    return basis, np.asarray(tris)


def geometry(  # ruff: ignore[too-many-arguments, too-many-positional-arguments] - The fixture audit accepts mesh arrays and the specimen transform.
    path: Path,
    xyz: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    frame: np.ndarray | None = None,
    offset: float | np.ndarray = 0,
) -> tuple[list[dict], bool]:
    """Sample distances in both directions for each tagged boundary.

    Returns:
        Distances at each sampling level and whether the samples converged.
    """
    frame = rotation(path) if frame is None else frame
    local = (xyz - offset) @ frame
    centers = (signatures(path)[:, :3] - offset) @ frame
    np.testing.assert_array_equal(np.unique(tags), np.arange(1, 9))
    levels = []
    for n in (4, 8, 16, 32, 64):
        basis, tris = _triangle_grid(n)
        by_tag = {}
        line = np.linspace(0, 1, n + 1)
        theta, z = np.meshgrid(np.linspace(0, np.pi, 4 * n + 1), 4 * line)
        rim = np.stack((4 + 1.5 * np.cos(theta), 1.5 * np.sin(theta), z), axis=-1)
        for tag, center in enumerate(centers, 1):
            points = basis @ local[faces[tags == tag]]
            skin = tris[None, :, :] + len(basis) * np.arange(len(points))[:, None, None]
            points = points.reshape(-1, 3)
            near, probes = _face_samples(points, center, line, rim)
            by_tag[tag] = [
                float(np.linalg.norm(points - near, axis=1).max()),
                _reverse_distance(points, skin.reshape(-1, 3), probes),
            ]
        levels.append({"n": n, "distances_mm": by_tag})
        if (
            n >= MIN_SAMPLE_LEVEL
            and np.max(
                np.abs(np.array(list(by_tag.values())) - list(levels[-2]["distances_mm"].values())),
            )
            < DISTANCE_CHANGE_MM
        ):
            return levels, True
    return levels, False


def worker(  # ruff: ignore[too-many-arguments, too-many-locals] - Each stage is timed in the same worker with its route and fixture settings.
    case: str,
    route: str,
    sag: float | None,
    size: float | None,
    stiffness: Callable[..., tuple[csr_matrix, dict[str, float]]] = tet._stiffness,  # ruff: ignore[private-member-access] - Use the same element assembly as the tube reference.
    *,
    bulk: float = 4,
    path: Path | None = None,
    frame: np.ndarray | None = None,
    offset: float | np.ndarray = 0,
) -> dict:
    """Generate and audit a curved mesh, then solve the manufactured load.

    Returns:
        Geometry and solution measurements, acceptance status and stage timings.
    """
    start = perf_counter()
    if path is None:
        path = FIXTURES / case
        np.testing.assert_equal(_digest(path), _hashes()[case])
    center = reference_energy(path)[0]
    norm = reference(path, np.asarray(center) - offset, frame)
    before = perf_counter()
    if route == "prism":
        m = meshers.generate_cad(path, method="prism", order=2, size=bulk, chord_tolerance=sag)
        xyz, cells, faces, tags = m.points, m.tetrahedra, m.surface, m.boundary_tags
    else:
        xyz, cells, faces, tags = tet.gmsh_quadratic(
            path,
            bulk,
            sag,
            import_options={"Mesh.SecondOrderLinear": 0},
            prepare=partial(size_face, size) if size else None,
        )
    generated = perf_counter()
    faces, tags = tet.quadratic_exterior(xyz, cells, faces, tags)
    mesh = meshers.Mesh(xyz - center, cells, faces, tags, (), {})
    with TemporaryDirectory() as folder:
        out = Path(folder) / "skin.vtkhdf"
        mesh.write_vtkhdf(out, surface=True)
        reader = vtkHDFReader()
        reader.SetFileName(str(out))
        reader.Update()
        grid = reader.GetOutput()
        read_faces = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(-1, 6)
        read_tags = vtk_to_numpy(grid.GetCellData().GetArray("BoundaryTag"))
        np.testing.assert_array_equal(read_faces, faces)
        np.testing.assert_array_equal(read_tags, tags)
        levels, converged = geometry(path, xyz, read_faces, read_tags, frame, offset)
    ready = perf_counter()
    q = rule(5)
    matrix, quality = stiffness(mesh.points, cells, young=2.5, poisson=0.25, rule=q)
    rhs = integrate(mesh, q)
    assembled = perf_counter()
    u, free, it, res = _solve_dirichlet(mesh, matrix, rhs, affine=False, field=field)
    solved = perf_counter()
    error = integrate(mesh, rule(7), u) / norm
    delta = abs(error - integrate(mesh, q, u) / norm)
    distance = np.max(list(levels[-1]["distances_mm"].values()))
    passed = converged and distance <= LIMIT and error <= TARGET and delta < QUADRATURE_LIMIT
    return {
        "status": "accepted" if passed else "missed_target",
        "sha256": _digest(path),
        "nodes": len(xyz),
        "cells": len(cells),
        "free_dofs": free,
        "iterations": it,
        "residual": res,
        "strain_energy": float(u.ravel() @ (matrix @ u.ravel()) / 2),
        "body_force_work": float(rhs @ u.ravel()),
        "geometry": levels,
        "converged": converged,
        "distance_mm": distance,
        "quality": quality,
        "relative_energy_error": error,
        "quadrature_change": delta,
        "reference_norm": norm,
        "generation_seconds": generated - before,
        "audit_seconds": ready - generated,
        "assembly_seconds": assembled - ready,
        "solve_seconds": solved - assembled,
        "total_seconds": perf_counter() - start,
        "worker_peak_bytes": worker_peak_bytes(),
    }


def main() -> None:
    """Measure curved notch settings across fixtures and repeat the passing cases."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    config = configuration()
    config["gmsh_options"]["Mesh.SecondOrderLinear"] = 0
    config["script_sha256"]["demos/solver/cad_notch_curved.py"] = _digest(Path(__file__))
    result = {
        "configuration": config,
        "bulk_size_mm": 4,
        "geometry_limit_mm": LIMIT,
        "relative_energy_limit": TARGET,
        "runs": [],
    }
    settings = [
        ("prism", None, None),
        ("prism", 0.025, None),
        ("gmsh", None, None),
        ("gmsh", 0.01, None),
        ("gmsh", 0.01, 0.5),
        ("gmsh", 0.005, 0.3),
    ]
    passed = set()
    jobs = [
        (case, *setting, r)
        for r in range(1, 4)
        for case in ("notch.step", "notch.iges", "rotated-notch.step", "rotated-notch.iges")
        for setting in settings
    ]
    with Job(parts=[str(j) for j in jobs]) as job:
        for case, route, sag, size, repeat in jobs:
            key = case, route, sag, size
            label = str((*key, repeat))
            with job.part(label) as part:
                if repeat > 1 and key not in passed:
                    continue
                part.update(0, "Generate, sample, and solve", repeat=repeat, force=True)
                start = perf_counter()
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row = pool.apply_async(worker, key).get(180)
                except Exception as exc:  # ruff: ignore[blind-except] - Archive every worker failure and continue the remaining cases.
                    row = {"status": "failed", "reason": repr(exc)}
                if row["status"] == "accepted":
                    passed.add(key)
                result["runs"].append(
                    dict(
                        case=case,
                        route=route,
                        rim_sag_mm=sag,
                        face_size_mm=size,
                        repeat=repeat,
                        worker_wall_seconds=perf_counter() - start,
                        **row,
                    ),
                )
                output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
