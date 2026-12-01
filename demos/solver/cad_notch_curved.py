# Copyright (c) 2026 Kevin Marchais
"""Measure curved Tet10 on the affine notch study's manufactured load."""

import argparse
import json
import multiprocessing
import os
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import meshers
import numpy as np
from scipy.spatial.transform import Rotation
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

from benchmarks.cad.metrics import _reverse_distance
from cad_cubic import S, field, signatures, reference_energy, tet, _solve_dirichlet
from cad_notch_fidelity import LIMIT, TARGET, configuration, size_face
from pueue_progress import Job
from tools.cad_benchmark import FIXTURES, _digest, _hashes
from tools.cad_tetrahedron import worker_peak_bytes


def rotation(path):
    axis = np.array([1.0, 2.0, 3.0])
    angle = 0.63 if path.stem.startswith("rotated") else 0
    return Rotation.from_rotvec(angle * axis / np.linalg.norm(axis)).as_matrix()


def reference(path, center, frame=None, height=4):
    # Independent rectangular and polar tensor-product integration on the CAD solid.
    x, w = np.polynomial.legendre.leggauss(16)
    a, b, c = np.meshgrid((x + 1) / 2, (x + 1) / 2, (x + 1) / 2, indexing="ij")
    weights = np.einsum("i,j,k->ijk", w, w, w) / 8
    direction = (rotation(path) if frame is None else frame)[0]

    def density(x, y, z):
        return 27 * S**2 * (direction[0] * x + direction[1] * y + direction[2] * z - center[0]) ** 4

    box = 96 * height * density(12 * a, 8 * b, height * c)
    hole = (
        2.25 * height * np.pi * a * density(4 + 1.5 * a * np.cos(np.pi * b), 1.5 * a * np.sin(np.pi * b), height * c)
    )
    return float(np.sqrt(np.sum(weights * (box - hole))))


def rule(n):
    x, w = np.polynomial.legendre.leggauss(n)
    a, b, c = np.meshgrid((x + 1) / 2, (x + 1) / 2, (x + 1) / 2, indexing="ij")
    bary = np.stack(((1 - a) * (1 - b) * (1 - c), a, (1 - a) * b, (1 - a) * (1 - b) * c), axis=-1)
    weights = np.einsum("i,j,k->ijk", w, w, w) * 0.75 * (1 - a) ** 2 * (1 - b)
    return bary.reshape(-1, 4), weights.ravel()


def integrate(mesh, quadrature, displacement=None):
    bary, weights = quadrature
    basis, deriv = tet._shape(bary, tet.TET_EDGES)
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
                * (2 * (strain**2).sum(axis=(-1, -2)) + strain.trace(axis1=-1, axis2=-2) ** 2)
            )
    return rhs.ravel() if displacement is None else float(np.sqrt(energy))


def geometry(path, xyz, faces, tags, frame=None, offset=0):
    frame = rotation(path) if frame is None else frame
    local = (xyz - offset) @ frame
    centers = (signatures(path)[:, :3] - offset) @ frame
    assert set(tags) == set(range(1, 9))
    levels = []
    for n in (4, 8, 16, 32, 64):
        ij = [(i, j) for i in range(n + 1) for j in range(n + 1 - i)]
        index = {p: k for k, p in enumerate(ij)}
        tris = []
        for i, j in ij:
            if i + j < n:
                tris.append([index[i, j], index[i + 1, j], index[i, j + 1]])
            if i + j < n - 1:
                tris.append([index[i + 1, j], index[i + 1, j + 1], index[i, j + 1]])
        uv = np.array(ij) / n
        basis, _ = tet._shape(np.column_stack((uv, 1 - uv.sum(1))), tet.TRI_EDGES)
        by_tag = {}
        line = np.linspace(0, 1, n + 1)
        theta, z = np.meshgrid(np.linspace(0, np.pi, 4 * n + 1), 4 * line)
        rim = np.stack((4 + 1.5 * np.cos(theta), 1.5 * np.sin(theta), z), axis=-1)
        for tag, center in enumerate(centers, 1):
            points = basis @ local[faces[tags == tag]]
            skin = np.array(tris)[None, :, :] + len(ij) * np.arange(len(points))[:, None, None]
            p = points.reshape(-1, 3)
            extent = np.array([12.0, 8.0, 4.0])
            plane = np.flatnonzero(np.minimum(abs(center), abs(center - extent)) < 1e-6)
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
                if axis == 1 and center[1] < 1e-6:
                    if center[0] < 4:
                        hi[0] = 2.5
                    else:
                        lo[0] = 5.5
                hi[axis] = lo[axis] = round(center[axis])
                near = np.clip(p, lo, hi)
                axes = [np.unique(l + (h - l) * line) for l, h in zip(lo, hi)]
                probes = np.stack(np.meshgrid(*axes), axis=-1).reshape(-1, 3)
                if axis == 2:
                    r = np.linalg.norm(near[:, :2] - [4, 0], axis=1)
                    mask = r < 1.5
                    near[mask, :2] = [4, 0] + (near[mask, :2] - [4, 0]) * 1.5 / r[mask, None]
                    probes = probes[np.linalg.norm(probes[:, :2] - [4, 0], axis=1) >= 1.5]
                    probes = np.vstack((probes, rim[0 if center[2] < 2 else -1]))
            by_tag[tag] = [
                float(np.linalg.norm(p - near, axis=1).max()),
                _reverse_distance(p, skin.reshape(-1, 3), probes),
            ]
        levels.append(dict(n=n, distances_mm=by_tag))
        if (
            n >= 16
            and np.max(
                np.abs(np.array(list(by_tag.values())) - list(levels[-2]["distances_mm"].values()))
            )
            < 0.00025
        ):
            return levels, True
    return levels, False


def worker(case, route, sag, size, stiffness=tet._stiffness, *, bulk=4, path=None, frame=None, offset=0):
    start = perf_counter()
    if path is None:
        path = FIXTURES / case
        assert _digest(path) == _hashes()[case]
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
    passed = converged and distance <= LIMIT and error <= TARGET and delta < 1e-4
    return dict(
        status="accepted" if passed else "missed_target",
        sha256=_digest(path),
        nodes=len(xyz),
        cells=len(cells),
        free_dofs=free,
        iterations=it,
        residual=res,
        strain_energy=float(u.ravel() @ (matrix @ u.ravel()) / 2),
        body_force_work=float(rhs @ u.ravel()),
        geometry=levels,
        converged=converged,
        distance_mm=distance,
        quality=quality,
        relative_energy_error=error,
        quadrature_change=delta,
        reference_norm=norm,
        generation_seconds=generated - before,
        audit_seconds=ready - generated,
        assembly_seconds=assembled - ready,
        solve_seconds=solved - assembled,
        total_seconds=perf_counter() - start,
        worker_peak_bytes=worker_peak_bytes(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    config = configuration()
    config["gmsh_options"]["Mesh.SecondOrderLinear"] = 0
    config["script_sha256"]["demos/solver/cad_notch_curved.py"] = _digest(Path(__file__))
    result = dict(
        configuration=config,
        bulk_size_mm=4,
        geometry_limit_mm=LIMIT,
        relative_energy_limit=TARGET,
        runs=[],
    )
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
                except Exception as exc:
                    row = dict(status="failed", reason=repr(exc))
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
                    )
                )
                output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
