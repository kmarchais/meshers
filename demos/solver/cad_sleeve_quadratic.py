# Copyright (c) 2026 Kevin Marchais

"""Compare quadratic meshes of the same stepped sleeve at fixed geometric and energy errors."""

from __future__ import annotations

import argparse
import json
import multiprocessing
from collections.abc import Callable
from itertools import starmap
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

import meshers
import numpy as np
from cad_t20 import SCALE
from cad_torus_quadratic import elasticity, reverse_distance
from cad_tube_quadratic import TRI_EDGES, _shape, gmsh_quadratic, quadratic_exterior  # ruff: ignore[import-private-name] - shared Tri6 basis.
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job

from demos.solver.solver_checks import require
from tools.cad_benchmark import _configuration, _digest  # ruff: ignore[import-private-name] - same benchmark provenance.

if TYPE_CHECKING:
    from types import ModuleType

PressureSolve = Callable[
    [np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[int, int]],
    dict[str, object],
]

PROFILE = np.array([(2, 0), (4, 0), (4, 2), (3.5, 2), (3, 3), (3, 5), (2, 5)])
BARY = np.array([(i, j, 6 - i - j) for i in range(7) for j in range(7 - i)]) / 6


DISTANCE_MM = 0.002
VOLUME_TOL = 0.001
ENERGY_TOL = 0.01


def reference() -> tuple[float, float]:
    """Return exact volume and displacement energy norm for the stepped meridian."""
    # Integrate 1 and 2*r**2 + z**2 over each annular slice. The latter is
    # the azimuthal average of the exact energy density divided by 4*SCALE**2.
    nodes, weights = np.polynomial.legendre.leggauss(3)
    volume = moment = 0.0
    for lo, hi, r0, r1 in [(0, 2, 4, 4), (2, 3, 3.5, 3), (3, 5, 3, 3)]:
        t = (nodes + 1) / 2
        z = lo + (hi - lo) * t
        r = r0 + (r1 - r0) * t
        w = weights * np.pi * (hi - lo) / 2
        volume += w @ (r**2 - 4)
        moment += w @ (r**4 - 16 + z**2 * (r**2 - 4))
    return volume, 2 * SCALE * np.sqrt(moment)


SEW_TOL_MM = 1e-5
CENTER_TOL_MM = 1e-7
TRACES_PER_SEAM = 2


def sew_sleeve(gmsh: ModuleType, report: dict) -> dict:
    """Sew the seven imported patches.

    Returns:
        Original straight trim endpoints, keyed by face tag.
    """
    model = gmsh.model
    occ = model.occ
    faces = model.getEntities(2)
    centers = np.array(list(starmap(occ.getCenterOfMass, faces)))
    report["raw_entities"] = [len(model.getEntities(i)) for i in range(4)]
    # Each periodic patch imports with two coincident straight meridian trims.
    trims = {}
    for face in faces:
        for _, tag in model.getBoundary([face], combined=False, oriented=False):
            if model.getType(1, tag) == "Line":
                bounds = model.getParametrizationBounds(1, tag)
                trims.setdefault(face[1], []).append(
                    model.getValue(1, tag, np.ravel(bounds)).reshape(2, 3),
                )
    start = perf_counter()
    occ.healShapes(
        tolerance=SEW_TOL_MM,
        fixDegenerated=False,
        fixSmallEdges=False,
        fixSmallFaces=False,
    )
    occ.synchronize()
    report["repair_s"] = perf_counter() - start
    report["sewn_entities"] = [len(model.getEntities(i)) for i in range(4)]
    require(
        faces == model.getEntities(2) and report["sewn_entities"] == [7, 11, 7, 1],
        "Unexpected sewn sleeve topology",
    )
    moved = np.linalg.norm(
        [occ.getCenterOfMass(*face) - centers[i] for i, face in enumerate(faces)],
        axis=1,
    )
    report["max_face_center_shift_mm"] = float(max(moved))
    require(max(moved) <= CENTER_TOL_MM, "Sewn face tags no longer match the original centers")

    return trims


def check_seams(gmsh: ModuleType, report: dict, trims: dict) -> None:
    """Check that both Tri6 traces use each Line3 seam segment and its midpoint."""
    model = gmsh.model
    counts = {}
    worst = 0.0
    for face in model.getEntities(2):
        boundary = [tag for _, tag in model.getBoundary([face], combined=False, oriented=True)]
        for seam in [tag for tag in boundary if tag > 0 and -tag in boundary]:
            lines = model.mesh.getElementsByType(8, seam)[1].reshape(-1, 3)
            tris = model.mesh.getElementsByType(9, face[1])[1].reshape(-1, 6)
            points = np.array([model.mesh.getNode(int(node))[0] for node in np.unique(lines)])
            require(len(trims[face[1]]) == TRACES_PER_SEAM, "Expected two original meridian trims")
            for a, b in trims[face[1]]:
                delta = b - a
                u = np.clip((points - a) @ delta / (delta @ delta), 0, 1)
                worst = max(
                    worst,
                    float(np.linalg.norm(points - a - u[:, None] * delta, axis=1).max()),
                )
            for a, b, mid in lines:
                matches = sum(
                    np.count_nonzero(
                        (
                            ((tris[:, i] == a) & (tris[:, j] == b))
                            | ((tris[:, i] == b) & (tris[:, j] == a))
                        )
                        & (tris[:, k] == mid),
                    )
                    for i, j, k in ((0, 1, 3), (1, 2, 4), (2, 0, 5))
                )
                require(matches == TRACES_PER_SEAM, "Sewn seam has inconsistent quadratic traces")
            counts[face[1]] = len(lines)
    require(
        set(counts) == {2, 4, 5, 7} and min(counts.values()) > 0,
        "Missing sleeve meridian seam",
    )
    require(worst <= SEW_TOL_MM, "Sewn seam moved beyond the sewing tolerance")
    report["max_seam_node_to_original_trim_mm"] = worst
    report["seam_segments_per_face"] = counts


def _segment_error(rz: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
    d = b - a
    t = np.clip((rz - a) @ d / (d @ d), 0, 1)
    return np.linalg.norm(rz - a - t[..., None] * d, axis=-1).max()


def _boundary_errors(
    xyz: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    *,
    sewn: bool,
) -> tuple[dict[int, int], float, float]:
    angles = (np.arange(37) + 0.313) * 2 * np.pi / 37
    segments = list(zip(PROFILE, np.roll(PROFILE, -1, axis=0), strict=True))
    forward = reverse = 0.0
    profile_tags = {}
    for tag in np.unique(tags):
        patch = faces[tags == tag]
        samples = _shape(BARY, TRI_EDGES)[0] @ xyz[patch]
        rz = np.stack((np.linalg.norm(samples[..., :2], axis=-1), samples[..., 2]), axis=-1)
        # Match the entire labelled patch to one independently specified finite segment.
        errors = [_segment_error(rz, a, b) for a, b in segments]
        face = int(np.argmin(errors))
        if sewn:
            require(face + 1 == tag, "Sewn face label differs from original profile order")
        profile_tags[face] = int(tag)
        forward = max(forward, errors[face])
        a, b = segments[face]
        r, z = (a + np.linspace(0, 1, 13)[:, None] * (b - a)).T
        cad = np.stack(
            np.broadcast_arrays(
                r[:, None] * np.cos(angles),
                r[:, None] * np.sin(angles),
                z[:, None],
            ),
            axis=-1,
        ).reshape(-1, 3)
        reverse = max(reverse, reverse_distance(xyz, patch, BARY, samples, cad))
    return profile_tags, forward, reverse


def evaluate(  # ruff: ignore[too-many-locals] - keep both directional errors and the timed solver measurements for each result.
    path: Path,
    route: str,
    size: float,
    *,
    oblique: bool = False,
    pressure: PressureSolve | None = None,
) -> dict[str, object]:
    """Measure one imported mesh in a fresh worker.

    Returns:
        Geometry, elasticity, timing and acceptance measurements.
    """
    start = perf_counter()
    repair = {}
    if route == "gmsh-sewn":
        trims = {}
        xyz, cells, skin, tags = gmsh_quadratic(
            path,
            size,
            prepare=lambda g: trims.update(sew_sleeve(g, repair)),
            audit=lambda g: check_seams(g, repair, trims),
        )
    elif route == "gmsh":
        xyz, cells, skin, tags = gmsh_quadratic(path, size)
    else:
        mesh = meshers.generate_cad(path, method="revolution", order=2, size=size)
        xyz, cells, skin, tags = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    generation = perf_counter() - start
    if oblique:
        # Apply loads and measure distances in the original specimen frame.
        turn = gp_Trsf()
        turn.SetRotation(gp_Ax1(gp_Pnt(3, -1, 2), gp_Dir(1, 2, -3)), 0.81)
        inverse = turn.Inverted()
        xyz = np.array([gp_Pnt(*point).Transformed(inverse).Coord() for point in xyz])
    faces, tags = quadratic_exterior(xyz, cells, skin, tags)
    volume, norm = reference()
    profile_tags, forward, reverse = _boundary_errors(xyz, faces, tags, sewn=bool(repair))
    try:
        if pressure is None:
            metrics = elasticity(xyz, cells, faces, tags, norm)
        else:
            require(len(profile_tags) == len(PROFILE), "Missing sleeve patch")
            metrics = pressure(xyz, cells, faces, tags, profile_tags)
    except (ValueError, RuntimeError) as exc:
        return dict(
            status="failed",
            reason=str(exc),
            generation_s=generation,
            matched_faces=len(profile_tags),
            forward_mm=forward,
            reverse_upper_bound_mm=reverse,
            **repair,
        )
    volume_error = abs(metrics["signed_solid_volume_mm3"] / volume - 1)
    passed = (
        len(profile_tags) == len(np.unique(tags)) == len(PROFILE)
        and max(forward, reverse) <= DISTANCE_MM
        and volume_error <= VOLUME_TOL
        and (pressure is not None or metrics["energy_error"] <= ENERGY_TOL)
    )
    return dict(
        status="accepted" if passed else "missed_target",
        generation_s=generation,
        forward_mm=forward,
        reverse_upper_bound_mm=reverse,
        matched_faces=len(profile_tags),
        relative_volume_error=volume_error,
        **repair,
        **metrics,
    )


def main() -> None:
    """Write all attempted settings, including failures, into the configuration snapshot."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--oblique",
        action="store_true",
        help="Use the obliquely rotated sleeve fixtures",
    )
    parser.add_argument(
        "--sewing-study",
        action="store_true",
        help="Repeat the oblique IGES grid with explicit sewing",
    )
    args = parser.parse_args()
    if args.sewing_study and not args.oblique:
        parser.error("--sewing-study requires --oblique")
    stem = "oblique-stepped-sleeve" if args.oblique else "stepped-sleeve"
    fixtures = [args.folder / f"{stem}.{ext}" for ext in ("step", "iges")]
    result = {
        "configuration": _configuration(),
        "inputs": {p.name: _digest(p) for p in fixtures},
        "limits": {
            "distance_mm": DISTANCE_MM,
            "relative_volume": VOLUME_TOL,
            "relative_energy": ENERGY_TOL,
        },
        "runs": [],
    }
    for script in (
        "cad_sleeve_quadratic.py",
        "cad_torus_quadratic.py",
        "cad_tube_quadratic.py",
        "cad_t20.py",
        "convergence.py",
    ):
        result["configuration"]["script_sha256"][f"demos/solver/{script}"] = _digest(
            Path(__file__).with_name(script),
        )
    cases = [
        (p, route, size)
        for p in fixtures
        for route in ("revolution", "gmsh")
        for size in (3.0, 2.5, 2.0, 1.5, 1.0, 0.65, 0.4)
    ]
    if args.sewing_study:
        cases = [
            (p, "gmsh-sewn", size)
            for p, route, size in cases
            if p.suffix == ".iges" and route == "gmsh"
        ]
    labels = [f"{p.name} {route} h={size}" for p, route, size in cases]
    with Job(parts=labels) as job:
        for label, (fixture, route, size) in zip(labels, cases, strict=True):
            with job.part(label) as part:
                part.update(0, "Generate, audit and solve", spacing=size, force=True)
                with multiprocessing.get_context("spawn").Pool(1) as pool:
                    try:
                        row = pool.apply_async(
                            evaluate,
                            (fixture, route, size),
                            {"oblique": args.oblique},
                        ).get(240)
                    except Exception as exc:  # ruff: ignore[blind-except] - retain third-party failures.
                        row = {"status": "failed", "reason": str(exc)}
                result["runs"].append(dict(input=fixture.name, route=route, size_mm=size, **row))
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
