# Copyright (c) 2026 Kevin Marchais
"""Compare two release bindings in fresh curved-notch solver workers."""

import argparse
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter

import numpy as np
from pueue_progress import Job
from scipy.spatial.transform import Rotation

import cad_notch_curved as study


def slab(path, frame, offset):
    height = 0.25
    start = perf_counter()
    full = study.meshers.generate_cad(path, method="prism", order=2, size=height)
    generated = perf_counter()
    z = (full.points - offset) @ frame[:, 2]
    selected = z <= height + 1e-7
    cells = full.tetrahedra[selected[full.tetrahedra].all(axis=1)]
    assert len(cells) * 16 == len(full.tetrahedra)
    retained = selected[full.surface].all(axis=1)
    faces = full.surface[retained]
    tags = full.boundary_tags[retained]
    cuts = []
    for corners in np.asarray(study.tet.linear.FACE_CORNERS):
        edges = corners[study.tet.TRI_EDGES]
        mids = [
            4 + next(i for i, edge in enumerate(study.tet.TET_EDGES) if set(edge) == set(pair))
            for pair in edges
        ]
        face = cells[:, [*corners, *mids]]
        cuts.append(face[(abs(z[face] - height) < 1e-7).all(axis=1)])
    cut = np.vstack(cuts)
    assert len(cut) * 3 == len(cells)
    ids = np.unique(cells)
    xyz = full.points[ids]
    cells = ids.searchsorted(cells)
    faces, tags = study.tet.quadratic_exterior(
        xyz, cells, ids.searchsorted(np.vstack((faces, cut))), np.r_[tags, np.full(len(cut), 9)]
    )
    center = np.asarray(study.reference_energy(path)[0])
    mesh = study.meshers.Mesh(xyz - center, cells, faces, tags, (), {})
    norm = study.reference(path, center - offset, frame, height)
    ready = perf_counter()
    q = study.rule(5)
    matrix, quality = study.tet._stiffness(mesh.points, cells, young=2.5, poisson=0.25, rule=q)
    rhs = study.integrate(mesh, q)
    assembled = perf_counter()
    u, free, iterations, residual = study._solve_dirichlet(
        mesh, matrix, rhs, affine=False, field=study.field
    )
    solved = perf_counter()
    error = study.integrate(mesh, study.rule(7), u) / norm
    return dict(
        status="solved",
        sha256=study._digest(path),
        cells=len(cells),
        nodes=len(ids),
        free_dofs=free,
        iterations=iterations,
        residual=residual,
        quality=quality,
        reference_norm=norm,
        relative_energy_error=error,
        quadrature_change=abs(error - study.integrate(mesh, q, u) / norm),
        generation_seconds=generated - start,
        assembly_seconds=assembled - ready,
        solve_seconds=solved - assembled,
        worker_peak_bytes=study.worker_peak_bytes(),
    )


def run(args):
    shape, ext, route, spacing = args.case
    stem = "notch" if shape == "original" else "rotated-notch"
    path = (args.holdout if shape == "holdout" else study.FIXTURES) / f"{stem}.{ext}"
    frame, offset = None, 0
    if shape == "holdout":
        axis = np.array([3, -2, 5])
        pivot = np.array([-4, 7, 2])
        frame = Rotation.from_rotvec(1.17 * axis / np.linalg.norm(axis)).as_matrix()
        offset = pivot - frame @ pivot
    if shape != "holdout":
        assert study._digest(path) == study._hashes()[path.name]
    if spacing == "slab":
        args.output.write_text(json.dumps(slab(path, frame, offset)))
        return
    row = study.worker(
        path.name, route, None, None, bulk=float(spacing), path=path, frame=frame, offset=offset
    )
    args.output.write_text(json.dumps(row))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="directory containing baseline meshers package")
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--slabs", action="store_true")
    parser.add_argument("--case", nargs=4)
    args = parser.parse_args()
    if args.case:
        run(args)
        return
    cases = list(
        itertools.product(
            ("original", "release", "holdout"),
            ("step", "iges"),
            ("baseline", "integrated", "gmsh"),
            ("4", "2", "0.8"),
        )
    )
    if args.slabs:
        cases = list(
            itertools.product(("holdout",), ("step", "iges"), ("baseline", "integrated"), ("slab",))
        )
    rows = {}
    with tempfile.TemporaryDirectory() as folder, Job(parts=[" ".join(c) for c in cases]) as job:
        result = Path(folder) / "worker.json"
        for shape, ext, variant, spacing in cases:
            key = " ".join((shape, ext, variant, spacing))
            with job.part(key) as part:
                part.update(
                    0,
                    "Generate and solve",
                    spacing_mm=0.25 if spacing == "slab" else float(spacing),
                )
                env = os.environ.copy()
                if variant == "baseline":
                    env["PYTHONPATH"] = str(args.baseline) + os.pathsep + env["PYTHONPATH"]
                route = "gmsh" if variant == "gmsh" else "prism"
                proc = subprocess.run(
                    [
                        sys.executable,
                        __file__,
                        args.baseline,
                        args.holdout,
                        result,
                        "--case",
                        shape,
                        ext,
                        route,
                        spacing,
                    ],
                    env=env,
                    capture_output=True,
                    text=True,
                )
                rows[key] = (
                    json.loads(result.read_text())
                    if proc.returncode == 0
                    else dict(
                        status="failed", error=proc.stderr.splitlines()[-1:] or proc.returncode
                    )
                )
                args.output.write_text(json.dumps(rows, indent=2) + "\n")
                job.result(key, cells=rows[key].get("cells", 0))
    if any(row["status"] == "failed" for row in rows.values()):
        raise SystemExit("One or more workers failed. See the output records.")


if __name__ == "__main__":
    main()
