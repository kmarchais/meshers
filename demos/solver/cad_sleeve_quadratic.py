# Copyright (c) 2026 Kevin Marchais

"""Compare quadratic meshes of the same stepped sleeve at fixed geometric and energy errors."""

import argparse
import json
import multiprocessing
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np
from cad_t20 import SCALE
from cad_torus_quadratic import elasticity, reverse_distance
from cad_tube_quadratic import TRI_EDGES, _shape, gmsh_quadratic, quadratic_exterior  # ruff: ignore[import-private-name] - shared Tri6 basis.
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job

from tools.cad_benchmark import _configuration, _digest  # ruff: ignore[import-private-name] - same benchmark provenance.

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


def evaluate(path: Path, route: str, size: float, *, oblique: bool = False) -> dict[str, object]:  # ruff: ignore[too-many-locals]
    """Measure one imported mesh in a fresh worker.

    Returns:
        Geometry, elasticity, timing and acceptance measurements.
    """
    start = perf_counter()
    if route == "gmsh":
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
    angles = (np.arange(37) + 0.313) * 2 * np.pi / 37
    forward = reverse = 0.0
    labels = set()
    for tag in np.unique(tags):
        patch = faces[tags == tag]
        samples = _shape(BARY, TRI_EDGES)[0] @ xyz[patch]
        rz = np.stack((np.linalg.norm(samples[..., :2], axis=-1), samples[..., 2]), axis=-1)
        # Match the entire labelled patch to one independently specified finite segment.
        errors = []
        segments = list(zip(PROFILE, np.roll(PROFILE, -1, axis=0), strict=True))
        for a, b in segments:
            d = b - a
            t = np.clip((rz - a) @ d / (d @ d), 0, 1)
            errors.append(np.linalg.norm(rz - a - t[..., None] * d, axis=-1).max())
        face = int(np.argmin(errors))
        labels.add(face)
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
    metrics = elasticity(xyz, cells, faces, tags, norm)
    volume_error = abs(metrics["signed_solid_volume_mm3"] / volume - 1)
    passed = (
        len(labels) == len(np.unique(tags)) == len(PROFILE)
        and max(forward, reverse) <= DISTANCE_MM
        and volume_error <= VOLUME_TOL
        and metrics["energy_error"] <= ENERGY_TOL
    )
    return dict(
        status="accepted" if passed else "missed_target",
        generation_s=generation,
        forward_mm=forward,
        reverse_upper_bound_mm=reverse,
        matched_faces=len(labels),
        relative_volume_error=volume_error,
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
    args = parser.parse_args()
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
