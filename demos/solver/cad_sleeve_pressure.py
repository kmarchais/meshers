# Copyright (c) 2026 Kevin Marchais

"""Compare bore-pressure compliance with a refined axisymmetric P2 solution."""

import json
import multiprocessing
from importlib.metadata import version
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import skfem as fem
from cad_sleeve_quadratic import evaluate
from cad_tube_quadratic import TRI_EDGES, _shape, _stiffness, _TRI_BARY, _TRI_WEIGHTS
from pueue_progress import Job
from scipy.sparse.linalg import spsolve
from skfem.helpers import ddot, sym_grad

from tools.cad_benchmark import _configuration, _digest
from tools.cad_tetrahedron import worker_peak_bytes


DEFAULT_POINTS = [(2, 0), (3.5, 0), (4, 0), (2, 2), (3.5, 2), (4, 2), (2, 3), (3, 3), (2, 5), (3, 5)]


def meridian(level, refine=None, points=DEFAULT_POINTS):
    triangles = [
        (0, 1, 4),
        (0, 4, 3),
        (1, 2, 5),
        (1, 5, 4),
        (3, 4, 7),
        (3, 7, 6),
        (6, 7, 9),
        (6, 9, 8),
    ]
    mesh = fem.MeshTri(np.array(points).T, np.array(triangles).T).refined(level)
    if refine is not None:
        centers = mesh.p[:, mesh.t].mean(axis=1)
        mesh = mesh.refined(np.flatnonzero(refine(*centers)))
    element = fem.ElementVector(fem.ElementTriP2())
    basis = fem.Basis(mesh, element, intorder=6)

    @fem.BilinearForm
    def stiffness(u, v, w):
        hoop_u, hoop_v = u[0] / w.x[0], v[0] / w.x[0]
        eu, ev = sym_grad(u), sym_grad(v)
        return (
            2
            * np.pi
            * w.x[0]
            * ((eu.trace() + hoop_u) * (ev.trace() + hoop_v) + 2 * (ddot(eu, ev) + hoop_u * hoop_v))
        )

    @fem.LinearForm
    def pressure(v, w):
        return 2 * np.pi * w.x[0] * v[0]

    bore = mesh.facets_satisfying(lambda x: x[0] == points[0][0])
    force = pressure.assemble(fem.FacetBasis(mesh, element, facets=bore))
    fixed = basis.get_dofs(lambda x: x[1] == 0)
    u = fem.solve(*fem.condense(stiffness.assemble(basis), force, D=fixed))
    return float(force @ u)


def solve(xyz, cells, faces, tags, profile_tags, *, expected_bore_area=20 * np.pi, linear_solve=None):
    start = perf_counter()
    matrix, geo = _stiffness(xyz, cells, young=2.5, poisson=0.25)
    bore = faces[tags == profile_tags[6]]
    coords = xyz[bore]
    shape, deriv = _shape(_TRI_BARY, TRI_EDGES)
    tangents = np.einsum("fni,qnr->fqri", coords, deriv)
    normal = np.cross(tangents[:, :, 1], tangents[:, :, 0])
    if np.any((normal[..., :2] * (shape @ coords)[..., :2]).sum(axis=-1) <= 0):
        raise ValueError("Inward pressure traction on bore")
    bore_area = float(np.linalg.norm(normal, axis=-1).sum(axis=0) @ (_TRI_WEIGHTS / 2))
    if abs(bore_area / expected_bore_area - 1) > 0.001:
        raise ValueError(f"Incorrect pressure area {bore_area} mm²")
    rhs = np.zeros_like(xyz)
    np.add.at(rhs, bore, np.einsum("q,qn,fqi->fni", _TRI_WEIGHTS / 2, shape, normal))
    free = np.ones_like(xyz, dtype=bool)
    free[faces[tags == profile_tags[0]]] = False
    free = free.ravel()
    k = matrix[free][:, free]
    f = rhs.ravel()[free]
    assembled = perf_counter()
    u = (linear_solve or spsolve)(k, f)
    return dict(
        **geo,
        cells=len(cells),
        nodes=len(xyz),
        free_dofs=len(u),
        bore_tag=profile_tags[6],
        bore_faces=len(bore),
        bore_area_mm2=bore_area,
        base_tag=profile_tags[0],
        compliance=float(f @ u),
        assembly_s=assembled - start,
        solve_s=perf_counter() - assembled,
        residual=float(np.linalg.norm(k @ u - f) / np.linalg.norm(f)),
        peak_rss_bytes=worker_peak_bytes(),
    )


def main():
    folder = Path("benchmarks/cad/corpus")
    output = Path(sys.argv[1])
    cases = [
        (p, route, size)
        for p in sorted(
            folder.glob("*stepped-sleeve.*"), key=lambda p: (p.name.startswith("oblique"), p.name)
        )
        for route in (
            ["revolution", "gmsh", "gmsh-sewn"] if p.suffix == ".iges" else ["revolution", "gmsh"]
        )
        for size in (2.5, 1.5, 1.0, 0.65)
    ]
    result = dict(
        configuration=_configuration(),
        inputs={p.name: _digest(p) for p, _, _ in cases},
        reference={},
        runs=[],
    )
    config = result["configuration"]
    config["gmsh_options"].update({"Mesh.ElementOrder": 2, "Mesh.Algorithm3D": 1})
    del config["gmsh_sweep"], config["gmsh_algorithm_3d"]
    result["configuration"]["versions"]["scikit-fem"] = version("scikit-fem")
    for name in (
        "cad_sleeve_pressure.py",
        "cad_sleeve_quadratic.py",
        "cad_tube_quadratic.py",
        "cad_torus_quadratic.py",
    ):
        result["configuration"]["script_sha256"]["demos/solver/" + name] = _digest(
            Path(__file__).with_name(name)
        )
    labels = [f"{p.name} {route} {size}" for p, route, size in cases]
    with Job(parts=["reference", *labels]) as job:
        with job.part("reference") as part:
            values = []
            for level in (2, 3, 4, 5):
                part.update((level - 2) / 4, "Refine meridian", level=level, force=True)
                values.append(meridian(level))
            allowance = 2 * abs(values[-1] - values[-2])
            if abs(values[-2] - values[-3]) <= allowance:
                raise ValueError("Reference refinement failed contraction check")
            result["reference"] = dict(levels=[2, 3, 4, 5], compliance=values, allowance=allowance)
        for label, (path, route, size) in zip(labels, cases, strict=True):
            with job.part(label) as part:
                part.update(0, "Generate, audit and solve", spacing=size, force=True)
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row = pool.apply_async(
                            evaluate,
                            (path, route, size),
                            dict(oblique=path.name.startswith("oblique"), pressure=solve),
                        ).get(240)
                    if "compliance" in row:
                        error = (abs(row["compliance"] - values[-1]) + allowance) / (
                            values[-1] - allowance
                        )
                        row["relative_error_with_allowance"] = error
                        if error > 0.01 or row["residual"] > 1e-8:
                            row["status"] = "missed_target"
                except Exception as exc:
                    row = dict(status="failed", reason=str(exc))
                result["runs"].append(dict(input=path.name, route=route, size_mm=size, **row))
                output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                part.update(1, row["status"], spacing=size, force=True)


if __name__ == "__main__":
    main()
