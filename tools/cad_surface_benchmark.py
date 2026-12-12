# Copyright (c) 2026 Kevin Marchais

"""Compare CAD surface triangulations from Meshers and Gmsh against the exact B-rep.

Both routes read the same STEP file and target the same edge length and tolerance.
Gmsh only serves as the reference mesher and, through its Open CASCADE kernel, as
the exact geometry for the audit, which measures both meshes the same way.
"""

from __future__ import annotations

import argparse
import contextlib
import datetime as dt
import hashlib
import importlib
import importlib.metadata
import json
import math
import os
import time
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

if __package__:
    from .benchmark_hardware import hardware_snapshot
    from .commands import run_command
else:
    from benchmark_hardware import hardware_snapshot
    from commands import run_command

if TYPE_CHECKING:
    from types import ModuleType

    from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parents[1]
CAD = ROOT / "benchmarks" / "cad"
GMSH_VERSION = "4.15.2"
ROUTES = ("meshers", "gmsh")
CASES = (
    "fixtures/box.step",
    "fixtures/plate.step",
    "fixtures/tube.step",
    "fixtures/notch.step",
    "fixtures/tilted-offset-tube.step",
    "features/sharp-v-notch.step",
    "features/short-bevel.step",
    "features/cross-bores.step",
    "features/ported-shell.step",
    "generalization/filleted-bracket.step",
    "generalization/elliptic-loft.step",
    "generalization/sealed-housing.step",
    "corpus/tilted-torus.step",
    "corpus/oblique-stepped-sleeve.step",
)
TOLERANCE_SHARE = 0.05  # Tolerance as a share of the target edge, the Meshers default.
PROBE_REFINEMENT = 8  # The reference probes are this many times denser than the target.
NEIGHBOURS = 32  # Candidate triangles per probe for the probe-to-mesh distance.
MATCH_SAMPLES = 256  # Centroids per tag when matching tags to CAD faces.


def curvature_segments(size: float, tolerance: float) -> int:
    """Gmsh segments per circle that keep the chord sag under `tolerance`.

    Gmsh sizes an edge `2 pi R / n` on a face of radius `R`, so its sag
    `h^2 / (8 R)` is largest where that size reaches the cap `size`, at
    `pi size / (4 n)`.

    Returns:
        The value of `Mesh.MeshSizeFromCurvature`.
    """
    return math.ceil(math.pi * size / (4 * tolerance))


def _gmsh_session(gmsh: ModuleType, path: Path) -> int:
    gmsh.initialize(readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    version = gmsh.option.getString("General.Version")
    if version != GMSH_VERSION:
        gmsh.finalize()
        msg = f"Expected libgmsh {GMSH_VERSION}, found {version}"
        raise ValueError(msg)
    gmsh.option.setNumber("General.NumThreads", 1)
    gmsh.model.occ.importShapes(str(path))
    gmsh.model.occ.synchronize()
    volumes = gmsh.model.getEntities(3)
    if len(volumes) != 1:
        gmsh.finalize()
        msg = "Expected one imported CAD volume"
        raise ValueError(msg)
    return volumes[0][1]


def gmsh_surface(
    gmsh: ModuleType,
    path: Path,
    size: float,
    tolerance: float,
) -> tuple[NDArray, NDArray, NDArray, str]:
    """Mesh the faces of the solid with Gmsh's Frontal-Delaunay surface mesher.

    Returns:
        Points, outward triangles, the Gmsh face tag of each triangle, and the construction method.

    Raises:
        ValueError: A face holds elements other than triangles.
    """
    volume = _gmsh_session(gmsh, path)
    try:
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.option.setNumber("Mesh.MeshSizeMax", size)
        gmsh.option.setNumber("Mesh.MeshSizeMin", size / 20)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_segments(size, tolerance))
        gmsh.option.setNumber("Mesh.RandomSeed", 1)
        gmsh.model.mesh.generate(2)
        ids, coordinates, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(ids)
        points = coordinates.reshape(-1, 3)[order]
        blocks = {}
        for _, face in gmsh.model.getBoundary([(3, volume)], oriented=False):
            types, _, nodes = gmsh.model.mesh.getElements(2, abs(face))
            if list(types) != [2]:
                msg = f"Gmsh face {abs(face)} has non-triangle elements"
                raise ValueError(msg)
            blocks[abs(face)] = np.searchsorted(ids[order], nodes[0]).reshape(-1, 3)
        triangles, tags = orient_faces(blocks)
        if _signed_volume(points, triangles) < 0:
            triangles = triangles[:, ::-1]
        return points, triangles, tags, "frontal-delaunay"
    finally:
        gmsh.finalize()


def _shared_edges(blocks: dict[int, NDArray]) -> dict[int, list[tuple[bool, list]]]:
    """For each face, the edges it shares, the way it runs each, and every face using it.

    Returns:
        `(forward, [(face, forward), ...])` per shared edge of each face.
    """
    owner: dict[tuple[int, int], list[tuple[int, bool]]] = {}
    for face, tri in blocks.items():
        for a, b in tri[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2).tolist():
            owner.setdefault((min(a, b), max(a, b)), []).append((face, a < b))
    shared: dict[int, list[tuple[bool, list]]] = {face: [] for face in blocks}
    for users in owner.values():
        for face, forward in users:
            if any(other != face for other, _ in users):
                shared[face].append((forward, users))
    return shared


def orient_faces(blocks: dict[int, NDArray]) -> tuple[NDArray, NDArray]:
    """Flip whole faces so that neighbouring faces wind their shared edges oppositely.

    Each face is wound consistently on its own; the faces are visited across their
    shared edges, flipping a face when it runs a shared edge the same way as an
    already oriented neighbour.

    Returns:
        The triangles of all faces and the face tag of each.
    """
    shared = _shared_edges(blocks)
    flipped: dict[int, bool] = {}
    for seed in blocks:
        if seed in flipped:
            continue
        flipped[seed] = False
        stack = [seed]
        while stack:
            face = stack.pop()
            for mine, users in shared[face]:
                for other, forward in users:
                    if other == face or other in flipped:
                        continue
                    # Opposite runs are consistent; equal runs need a flip.
                    flipped[other] = flipped[face] ^ (forward == mine)
                    stack.append(other)
    triangles = [tri[:, ::-1] if flipped[face] else tri for face, tri in blocks.items()]
    tags = [np.full(len(tri), face, dtype=np.int64) for face, tri in blocks.items()]
    return np.vstack(triangles), np.concatenate(tags)


def meshers_surface(
    meshers: ModuleType,
    path: Path,
    size: float,
    tolerance: float,
) -> tuple[NDArray, NDArray, NDArray, str]:
    """Mesh the faces of the solid with `meshers.generate_cad_surface`.

    Returns:
        Points, outward triangles, the one-based CAD face index of each triangle, and the construction method.
    """
    mesh = meshers.generate_cad_surface(path, size=size, tolerance=tolerance)
    return (
        np.asarray(mesh.points, dtype=float),
        np.asarray(mesh.triangles, dtype=np.int64),
        np.asarray(mesh.boundary_tags, dtype=np.int64),
        mesh.diagnostics["seed_method"],
    )


def point_triangle_distance(  # ruff: ignore[too-many-locals] - Ericson's named dot products.
    p: NDArray,
    a: NDArray,
    b: NDArray,
    c: NDArray,
) -> NDArray:
    """Distance from each point to its triangle, row by row (Ericson's region tests).

    Returns:
        One distance per row.
    """
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = np.einsum("ij,ij->i", ab, ap), np.einsum("ij,ij->i", ac, ap)
    bp, cp = p - b, p - c
    d3, d4 = np.einsum("ij,ij->i", ab, bp), np.einsum("ij,ij->i", ac, bp)
    d5, d6 = np.einsum("ij,ij->i", ab, cp), np.einsum("ij,ij->i", ac, cp)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    with np.errstate(divide="ignore", invalid="ignore"):
        denom = va + vb + vc
        v, w = vb / denom, vc / denom
        closest = a + ab * v[:, None] + ac * w[:, None]
        edge_ab = (vc <= 0) & (d1 >= 0) & (d3 <= 0)
        closest[edge_ab] = (a + ab * (d1 / (d1 - d3))[:, None])[edge_ab]
        edge_ac = (vb <= 0) & (d2 >= 0) & (d6 <= 0)
        closest[edge_ac] = (a + ac * (d2 / (d2 - d6))[:, None])[edge_ac]
        edge_bc = (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0)
        t = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        closest[edge_bc] = (b + (c - b) * t[:, None])[edge_bc]
    for mask, corner in (
        ((d1 <= 0) & (d2 <= 0), a),
        ((d3 >= 0) & (d4 <= d3), b),
        ((d6 >= 0) & (d5 <= d6), c),
    ):
        closest[mask] = corner[mask]
    return np.linalg.norm(p - closest, axis=1)


def probe_distance(points: NDArray, triangles: NDArray, probes: NDArray) -> NDArray:
    """Distance from each probe to the nearest of its candidate triangles.

    The candidates are the triangles with the nearest centroids, so the result is
    an upper bound on the distance to the mesh.

    Returns:
        One distance per probe.
    """
    from scipy.spatial import cKDTree  # ruff: ignore[import-outside-top-level] - audit only.

    corners = points[triangles]
    k = min(NEIGHBOURS, len(triangles))
    _, near = cKDTree(corners.mean(axis=1)).query(probes, k=k)
    near = near.reshape(len(probes), k)
    distance = np.full(len(probes), np.inf)
    for j in range(k):
        tri = corners[near[:, j]]
        distance = np.minimum(
            distance,
            point_triangle_distance(probes, tri[:, 0], tri[:, 1], tri[:, 2]),
        )
    return distance


def open_edges(triangles: NDArray) -> int:
    """Count directed edges that repeat or have no opposite twin.

    Returns:
        Zero for a closed, consistently wound surface.
    """
    directed = triangles[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    unique, counts = np.unique(directed, axis=0, return_counts=True)
    present = {tuple(edge) for edge in unique.tolist()}
    lonely = sum(1 for a, b in present if (b, a) not in present)
    return int(np.sum(counts > 1) + lonely)


def triangle_quality(points: NDArray, triangles: NDArray) -> NDArray:
    """Radius ratio: twice the inradius over the circumradius, one for equilateral.

    Returns:
        One ratio per triangle.
    """
    p = points[triangles]
    lengths = np.linalg.norm(p[:, [1, 2, 0]] - p[:, [2, 0, 1]], axis=2)
    a, b, c = lengths.T
    s = 0.5 * (a + b + c)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.nan_to_num(8 * (s - a) * (s - b) * (s - c) / (a * b * c))


def _signed_volume(points: NDArray, triangles: NDArray) -> float:
    p = points[triangles]
    return float(np.einsum("ij,ij->i", p[:, 0], np.cross(p[:, 1], p[:, 2])).sum() / 6)


def _project(gmsh: ModuleType, dim: int, tag: int, samples: NDArray) -> NDArray:
    closest, _ = gmsh.model.getClosestPoint(dim, tag, samples.ravel().tolist())
    return np.linalg.norm(np.reshape(closest, (-1, 3)) - samples, axis=1)


def _curve_gap(gmsh: ModuleType, curves: object, samples: NDArray) -> NDArray:
    """Distance from each sample to the nearest of `curves`, skipping degenerate edges.

    A degenerate edge, such as the pole of a sphere, has no 3D curve to project on;
    its point is also an end of the face's other curves.

    Returns:
        One distance per sample, infinite when no curve has geometry.
    """
    gap = np.full(len(samples), np.inf)
    for curve in curves:
        with contextlib.suppress(Exception):
            gap = np.minimum(gap, _project(gmsh, 1, curve, samples))
    return gap


def _face_map(
    gmsh: ModuleType,
    points: NDArray,
    triangles: NDArray,
    tags: NDArray,
) -> tuple[dict[int, int], float]:
    """Assign each result tag to one Gmsh face, one to one.

    The cost of a pair adds two 95th percentile distances: from the tag's triangle
    centroids to the face, and from the vertices on the tag's border to the curves
    bounding the face. The second separates faces that lie on one surface, such as
    the halves of a split cylinder. The assignment minimises the summed cost.

    Returns:
        The face of each tag and the largest assigned cost in millimetres.
    """
    from scipy.optimize import linear_sum_assignment  # ruff: ignore[import-outside-top-level] - audit only.

    faces = [tag for _, tag in gmsh.model.getEntities(2)]
    curves = {
        face: [abs(c) for _, c in gmsh.model.getBoundary([(2, face)], oriented=False)]
        for face in faces
    }
    labels = np.unique(tags)
    # Vertices where triangles of two tags meet, per tag.
    edges = triangles[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    edge_tags = np.repeat(tags, 3)
    owner = dict(zip(map(tuple, edges.tolist()), edge_tags.tolist(), strict=True))
    border: dict[int, set[int]] = {int(t): set() for t in labels}
    for (a, b), t in owner.items():
        if owner.get((b, a), t) != t:
            border[t].update((a, b))
    cost = np.empty((len(labels), len(faces)))
    for i, tag in enumerate(labels):
        centroids = points[triangles[tags == tag]].mean(axis=1)
        sample = centroids[:: max(1, len(centroids) // MATCH_SAMPLES)]
        rim = points[sorted(border[int(tag)])]
        rim = rim[:: max(1, len(rim) // MATCH_SAMPLES)]
        for j, face in enumerate(faces):
            cost[i, j] = np.percentile(_project(gmsh, 2, face, sample), 95)
            if len(rim) and curves[face]:
                gap = _curve_gap(gmsh, curves[face], rim)
                cost[i, j] += np.percentile(gap, 95)
    rows, cols = linear_sum_assignment(cost)
    mapping = {int(labels[i]): faces[j] for i, j in zip(rows, cols, strict=True)}
    return mapping, float(cost[rows, cols].max())


def _feature_deviation(
    gmsh: ModuleType,
    points: NDArray,
    triangles: NDArray,
    tags: NDArray,
    mapping: dict[int, int],
) -> tuple[int, float]:
    """Distance from the midpoints of edges between two tags to the curves their faces share.

    Returns:
        The number of such edges and the largest distance; infinite when two
        faces meet in the mesh but share no CAD curve.
    """
    boundary = {
        face: {abs(c) for _, c in gmsh.model.getBoundary([(2, face)], oriented=False)}
        for face in mapping.values()
    }
    edges = triangles[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2).tolist()
    owner = {(a, b): t for (a, b), t in zip(edges, np.repeat(tags, 3).tolist(), strict=True)}
    pairs: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for (a, b), t in owner.items():
        other = owner.get((b, a))
        if a < b and other is not None and other != t:
            pairs.setdefault((min(t, other), max(t, other)), []).append((a, b))
    worst, count = 0.0, 0
    for (t, other), edge_list in pairs.items():
        count += len(edge_list)
        shared = boundary[mapping[t]] & boundary[mapping[other]]
        if not shared:
            worst = math.inf
            continue
        ends = np.asarray(edge_list)
        midpoints = 0.5 * (points[ends[:, 0]] + points[ends[:, 1]])
        gap = _curve_gap(gmsh, shared, midpoints)
        worst = max(worst, float(gap.max()))
    return count, worst


def audit(  # ruff: ignore[too-many-locals] - one audit record from shared arrays.
    gmsh: ModuleType,
    path: Path,
    size: float,
    mesh: tuple[NDArray, NDArray, NDArray],
) -> dict:
    """Measure a closed triangle surface against the exact B-rep of `path`.

    Returns:
        Distances in both directions, sharp-edge deviation, volume, topology and quality.
    """
    points, triangles, tags = mesh
    volume_tag = _gmsh_session(gmsh, path)
    try:
        exact_volume = gmsh.model.occ.getMass(3, volume_tag)
        faces = [tag for _, tag in gmsh.model.getEntities(2)]
        mapping, match_cost = _face_map(gmsh, points, triangles, tags)
        # Mesh to CAD: vertices, centroids and edge midpoints, each against its own face.
        corners = points[triangles]
        samples = np.concatenate(
            [corners, corners.mean(axis=1, keepdims=True), 0.5 * (corners + corners[:, [1, 2, 0]])],
            axis=1,
        )
        to_cad = np.zeros(samples.shape[:2])
        for tag, face in mapping.items():
            rows = tags == tag
            to_cad[rows] = _project(gmsh, 2, face, samples[rows].reshape(-1, 3)).reshape(-1, 7)
        # Sharp edges: midpoints of edges between two tags, against the CAD curves
        # the two faces share.
        feature_edges, feature = _feature_deviation(gmsh, points, triangles, tags, mapping)
        # CAD to mesh: nodes of a dense Gmsh mesh lie on the exact faces.
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.option.setNumber("Mesh.MeshSizeMax", size / PROBE_REFINEMENT)
        gmsh.option.setNumber("Mesh.MeshSizeMin", size / (20 * PROBE_REFINEMENT))
        gmsh.option.setNumber(
            "Mesh.MeshSizeFromCurvature",
            4 * curvature_segments(1, TOLERANCE_SHARE),
        )
        gmsh.model.mesh.generate(2)
        probes = gmsh.model.mesh.getNodes()[1].reshape(-1, 3)
    finally:
        gmsh.finalize()
    to_mesh = probe_distance(points, triangles, probes)
    quality = triangle_quality(points, triangles)
    volume = _signed_volume(points, triangles)
    return {
        "triangles": len(triangles),
        "points": len(points),
        "open_edges": open_edges(triangles),
        "faces_cad": len(faces),
        "faces_tagged": len(mapping),
        "face_match_mm": match_cost,
        "max_mesh_to_cad_mm": float(to_cad.max()),
        "mean_mesh_to_cad_mm": float(to_cad.mean()),
        "max_cad_to_mesh_mm": float(to_mesh.max()),
        "probes": len(probes),
        "feature_edges": feature_edges,
        "max_feature_edge_to_curve_mm": feature,
        "volume_mm3": volume,
        "exact_volume_mm3": exact_volume,
        "volume_error_relative": (volume - exact_volume) / exact_volume,
        "quality_min": float(quality.min()),
        "quality_p01": float(np.percentile(quality, 1)),
        "quality_mean": float(quality.mean()),
    }


def checks(row: dict) -> dict:
    """Pass or fail each acceptance criterion of an audited run.

    Returns:
        `closed`, `faces_matched` and `within_tolerance` flags.
    """
    tolerance = row["tolerance_mm"]
    return {
        "closed": row["open_edges"] == 0,
        "faces_matched": row["faces_tagged"] == row["faces_cad"]
        and row["face_match_mm"] <= tolerance,
        "within_tolerance": max(row["max_mesh_to_cad_mm"], row["max_cad_to_mesh_mm"]) <= tolerance,
    }


def _sizes(gmsh: ModuleType, path: Path, relative: list[float]) -> list[float]:
    _gmsh_session(gmsh, path)
    try:
        box = np.array(gmsh.model.getBoundingBox(-1, -1))
    finally:
        gmsh.finalize()
    diagonal = float(np.linalg.norm(box[3:] - box[:3]))
    return [round(r * diagonal, 6) for r in relative]


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _measure(
    route: str,
    modules: dict[str, ModuleType],
    path: Path,
    size: float,
    audits: dict,
) -> dict:
    """Mesh once, then audit, reusing the audit of an identical earlier repeat.

    Returns:
        The timing and audit fields of one run.
    """
    mesher = meshers_surface if route == "meshers" else gmsh_surface
    start = time.perf_counter()
    points, triangles, tags, method = mesher(modules[route], path, size, TOLERANCE_SHARE * size)
    seconds = time.perf_counter() - start
    key = (path, size, route)
    digest = hashlib.sha256(points.tobytes() + triangles.tobytes() + tags.tobytes()).hexdigest()
    if key not in audits or audits[key][0] != digest:
        audits[key] = (digest, audit(modules["gmsh"], path, size, (points, triangles, tags)))
    return {"ok": True, "seconds": seconds, "method": method, "mesh_sha256": digest} | audits[key][
        1
    ]


def main() -> None:
    """Run every case, route, size and repeat, and write one JSON snapshot."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs="+", default=list(CASES), help="paths under benchmarks/cad")
    parser.add_argument("--route", nargs="+", choices=ROUTES, default=list(ROUTES))
    parser.add_argument(
        "--relative-size",
        nargs="+",
        type=float,
        default=[0.05, 0.025],
        help="target edge as a share of the bounding-box diagonal",
    )
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    modules = {name: importlib.import_module(name) for name in ROUTES}
    plan = [
        (case, size, repeat)
        for case in args.case
        for size in _sizes(modules["gmsh"], CAD / case, args.relative_size)
        for repeat in range(args.repeats)
    ]
    progress = contextlib.nullcontext()
    if os.getenv("PUEUE_WORKER_ID"):
        progress = importlib.import_module("pueue_progress").Job(
            parts=[f"{case} {size:g} mm repeat {repeat}" for case, size, repeat in plan],
        )
    rows = []
    snapshot = {
        "configuration": {
            "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
            "hardware": hardware_snapshot(),
            "versions": {
                name: importlib.metadata.version(name)
                for name in ("meshers", "gmsh", "numpy", "scipy")
            },
            "git_head": run_command(
                "git",
                "rev-parse",
                "HEAD",
                cwd=ROOT,
                stdout_encoding="utf-8",
            ).stdout.strip()
            if (ROOT / ".git").exists()
            else None,
            "script_sha256": _sha256(Path(__file__)),
            "tolerance_share": TOLERANCE_SHARE,
            "gmsh": {"algorithm": 6, "size_min_share": 1 / 20, "threads": 1, "seed": 1},
            "meshers": {"min_size_share": 1 / 20, "gradation": 0.3, "iterations": 10},
            "probe_refinement": PROBE_REFINEMENT,
        },
        "runs": rows,
    }
    audits: dict = {}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with progress as job:
        for case, size, repeat in plan:
            label = f"{case} {size:g} mm repeat {repeat}"
            part = job.part(label) if job else contextlib.nullcontext()
            with part as sample:
                # Alternate the route order between repeats.
                routes = args.route if repeat % 2 == 0 else args.route[::-1]
                for done, route in enumerate(routes):
                    row = {
                        "case": case,
                        "sha256": _sha256(CAD / case),
                        "route": route,
                        "size_mm": size,
                        "tolerance_mm": TOLERANCE_SHARE * size,
                        "repeat": repeat,
                    }
                    try:
                        row |= _measure(route, modules, CAD / case, size, audits)
                        row |= checks(row)
                    except Exception as error:  # ruff: ignore[blind-except] - failures stay in the results.
                        row |= {"ok": False, "error": f"{type(error).__name__}: {error}"}
                    rows.append(row)
                    args.output.write_text(json.dumps(snapshot, indent=1) + "\n", encoding="utf-8")
                    if sample:
                        error = max(
                            row.get("max_mesh_to_cad_mm", 0),
                            row.get("max_cad_to_mesh_mm", 0),
                        )
                        sample.update(
                            (done + 1) / len(routes),
                            f"{label} {route}",
                            triangles=row.get("triangles", 0),
                            error_over_tolerance=error / row["tolerance_mm"],
                            mesh_seconds=row.get("seconds", 0),
                            force=True,
                        )


if __name__ == "__main__":
    main()
