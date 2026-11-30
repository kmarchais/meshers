# Copyright (c) 2026 Kevin Marchais

"""Compare Tet4 energy errors on the pinned t20 component."""

import argparse
import json
import multiprocessing
import time
from pathlib import Path

import gmsh
import meshers
import numpy as np
from convergence import ElementQuadrature, _solve_dirichlet
from meshers._cad_import import read_solid
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from pueue_progress import Job

from tools.cad_benchmark import _configuration, _digest, _gmsh_arrays
from tools.cad_corpus import MODELS, _audit, _inspect, _wheel_files
from tools.cad_tetrahedron import worker_peak_bytes

CASE = "tutorials/t20_data.step"
ROOT = Path(__file__).resolve().parents[2]
TARGET = 0.10
SCALE = 0.001  # inverse millimetres


def field(points, *, affine=False):
    """Quadratic displacement on coordinates relative to the OCC centroid, in mm."""
    u = np.zeros_like(points)
    u[..., 0] = SCALE * (points**2).sum(axis=-1)
    grad = np.zeros((*points.shape, 3))
    grad[..., 0, :] = 2 * SCALE * points
    force = np.zeros_like(points)
    force[..., 0] = -10 * SCALE
    return u, grad, force


def red_refine(arrays):
    """Split each Tet4 into eight along its shortest octahedron diagonal."""
    points, tets, skin, tags = arrays
    midpoints = {}
    new_points = []

    def midpoint(a, b):
        edge = (min(a, b), max(a, b))
        if edge not in midpoints:
            midpoints[edge] = len(points) + len(new_points)
            new_points.append((points[a] + points[b]) / 2)
        return midpoints[edge]

    children = []
    for a, b, c, d in tets:
        ab, ac, ad = midpoint(a, b), midpoint(a, c), midpoint(a, d)
        bc, bd, cd = midpoint(b, c), midpoint(b, d), midpoint(c, d)
        children.extend(((a, ab, ac, ad), (b, ab, bd, bc), (c, ac, bc, cd), (d, ad, cd, bd)))
        diagonals = (
            (ab, cd, (ac, ad, bd, bc)),
            (ac, bd, (ab, ad, cd, bc)),
            (ad, bc, (ab, ac, cd, bd)),
        )
        x, y, ring = min(
            diagonals,
            key=lambda pair: np.linalg.norm(
                new_points[pair[0] - len(points)] - new_points[pair[1] - len(points)]
            ),
        )
        children.extend((x, y, ring[i - 1], ring[i]) for i in range(4))

    boundary = []
    for a, b, c in skin:
        ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
        boundary.extend(((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)))
    points = np.vstack((points, new_points))
    children = np.asarray(children)
    vertices = points[children]
    flip = np.linalg.det(vertices[:, 1:] - vertices[:, :1]) < 0
    children[flip] = children[flip][:, [1, 0, 2, 3]]
    return points, children, np.asarray(boundary), np.repeat(tags, 4)


def evaluate(route, divisions, archive, level=0):
    step = _wheel_files()[0][CASE]
    if _digest(step) != MODELS[CASE]:
        raise ValueError("Unexpected STEP digest")
    cad = _inspect(step)
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(read_solid(step)[0], props, Eps=1e-9, OnlyClosed=True)
    inertia = props.MatrixOfInertia()
    second = np.array([inertia.Value(i, i) for i in (1, 2, 3)])
    moments = second.sum() / 2 - second
    norm = 2 * SCALE * np.sqrt(moments @ [3, 1, 1])
    start = time.perf_counter()
    if route == "fan":
        replay = json.loads((ROOT / "benchmarks/cad/partition/2026-12-01-replay.json").read_text())
        row = next(r for r in replay["runs"] if r["case"] == CASE and r["divisions"] == divisions)
        if _digest(archive) != row["archive"]["sha256"]:
            raise ValueError("Unexpected archived fan digest")
        with np.load(archive) as data:
            arrays = tuple(data[k] for k in ("points", "tetrahedra", "surface", "boundary_tags"))
        generation = row["inspection_and_generation_seconds"]
    else:
        arrays = _gmsh_arrays(gmsh, step, cad["max_extent_mm"] / divisions, route)
        generation = time.perf_counter() - start
    start = time.perf_counter()
    for _ in range(level):
        arrays = red_refine(arrays)
    refinement = time.perf_counter() - start if level else 0.0
    audit = _audit(step, cad, arrays)
    points, tets, skin, tags = arrays
    center = props.CentreOfMass().Coord()
    mesh = meshers.Mesh(points - center, tets, skin, tags, (), {})
    row = dict(
        geometry=audit,
        refinement_seconds=refinement,
        generation_seconds=generation,
        centroid_mm=center,
        reference_energy_norm=norm,
        central_second_moments_mm5=moments.tolist(),
    )
    if audit["status"] != "ok":
        return dict(row, status="geometry_failed")
    start = time.perf_counter()
    q = ElementQuadrature.from_mesh(mesh, affine=False, field=field)
    matrix, rhs = q.assemble()
    assembled = time.perf_counter()
    u, free, iterations, residual = _solve_dirichlet(mesh, matrix, rhs, affine=False, field=field)
    solved = time.perf_counter()
    error = q.errors(u)["energy_error"] / norm
    return dict(
        row,
        status="accepted" if error <= TARGET else "missed_target",
        nodes_per_dirichlet_face={int(t): len(np.unique(skin[tags == t])) for t in np.unique(tags)},
        relative_energy_error=error,
        free_dofs=free,
        generation_through_solve_seconds=generation + refinement + (solved - start),
        cg_iterations=iterations,
        relative_residual=residual,
        assembly_seconds=assembled - start,
        solve_seconds=solved - assembled,
        worker_peak_bytes=worker_peak_bytes(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--refine-fan", action="store_true", help="Try two red levels (125,952 cells maximum)"
    )
    args = parser.parse_args()
    settings = [("fan", 3), ("gmsh-delaunay", 12), ("gmsh-hxt", 12), ("gmsh-delaunay", 24)]
    settings = [(r, d, 0) for r, d in settings]
    if args.refine_fan:
        settings = [("fan", 3, level) for level in (1, 2)]
    labels = [f"{r} {d} level {level}" for r, d, level in settings]
    result = dict(
        configuration=_configuration(),
        step_sha256=MODELS[CASE],
        fan_sha256=_digest(args.archive),
        relative_energy_limit=TARGET,
        runs=[],
    )
    for source in ("demos/solver/cad_t20.py", "demos/solver/convergence.py", "tools/cad_corpus.py"):
        result["configuration"]["script_sha256"][source] = _digest(ROOT / source)
    with Job(parts=labels) as job:
        for (route, divisions, level), label in zip(settings, labels, strict=True):
            with job.part(label) as part:
                part.update(
                    0,
                    "Audit geometry and solve elasticity",
                    divisions=divisions,
                    force=True,
                )
                start = time.perf_counter()
                with multiprocessing.get_context("spawn").Pool(1) as pool:
                    try:
                        row = pool.apply_async(
                            evaluate, (route, divisions, args.archive, level)
                        ).get(180)
                    except Exception as exc:
                        row = dict(status="failed", reason=f"{type(exc).__name__}: {exc}")
                result["runs"].append(
                    dict(
                        route=route,
                        refinement_level=level,
                        divisions=divisions,
                        wall_seconds=time.perf_counter() - start,
                        **row,
                    )
                )
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))
                if args.refine_fan and row["status"] != "missed_target":
                    break


if __name__ == "__main__":
    main()
