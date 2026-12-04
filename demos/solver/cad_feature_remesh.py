# Copyright (c) 2026 Kevin Marchais

"""Adapt saved Tet4 seeds using the physical surfaces of the feature benchmarks."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING

import meshers
import numpy as np
from meshers._cad_import import read_solid  # ruff: ignore[import-private-name] - same CAD face ordering as the corpus auditor.
from meshers._cad_polyhedral import _plane_field, _supports  # ruff: ignore[import-private-name] - same CAD supports as native convex cutter.
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

if TYPE_CHECKING:
    from collections.abc import Callable

RADIUS = 1.5
HALF_WIDTH = 4.0
BOX_FACES = 6
CROSS_PATCHES = 10
PLANE_TOL_MM = 1e-6


def _cross_fields() -> dict[str, Callable]:
    fields = {}
    for axis, vector in enumerate(np.eye(3)):
        for sign in (-1, 1):
            normal = sign * vector
            fields[f"cap_{axis}_{sign}"] = _plane_field(HALF_WIDTH * normal, normal)
    fields["x_bore"] = lambda _x, y, z: RADIUS - np.sqrt(y * y + z * z)
    fields["z_bore"] = lambda x, y, _z: RADIUS - np.sqrt(x * x + y * y)
    return fields


def _cross_patches(path: Path) -> dict[tuple[int, int], int]:
    _, faces = read_solid(path)
    patches = {}
    for tag, face in enumerate(faces, 1):
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face, props)
        center = np.array(props.CentreOfMass().Coord())
        axis = int(np.argmax(abs(center)))
        sense = int(np.sign(center[axis]))
        if abs(abs(center[axis]) - HALF_WIDTH) < PLANE_TOL_MM:
            key = (2 * axis + int(sense > 0), 0)
        else:
            key = ({0: BOX_FACES, 2: BOX_FACES + 1}[axis], sense)
        patches[key] = tag
    if len(patches) != len(faces) or len(patches) != CROSS_PATCHES:
        msg = "Cross-bore CAD face identifiers are ambiguous"
        raise ValueError(msg)
    return patches


def _tagged(mesh: meshers.Mesh, patches: dict, *, box_caps: bool = False) -> meshers.Mesh:
    bits = np.bitwise_and.reduce(mesh.constraint_masks[mesh.surface], axis=1)
    if box_caps:
        bits <<= BOX_FACES
        caps = mesh.boundary_tags > 0
        bits[caps] = 1 << (mesh.boundary_tags[caps] - 1)
    if np.any((bits == 0) | ((bits & (bits - 1)) != 0)):
        msg = "Returned surface triangle lacks a unique physical support"
        raise ValueError(msg)
    tags = np.zeros(len(bits), dtype=np.int64)
    centers = mesh.points[mesh.surface].mean(axis=1)
    for (support, sense), tag in patches.items():
        mask = bits == 1 << support
        if sense:
            axis = 0 if support == BOX_FACES else 2
            mask &= sense * centers[:, axis] > 0
        tags[mask] = tag
    if not np.all(tags):
        msg = "Physical surface triangle could not be assigned to an original CAD face"
        raise ValueError(msg)
    return replace(mesh, boundary_tags=tags)


def implicit_shell(path: Path, cells: int) -> meshers.Mesh:
    """Clip the analytic thin wall and port on a padded grid.

    Returns:
        Tet4 mesh with the exchange surface identifiers.
    """
    from cad_ported_shell import shell_supports  # ruff: ignore[import-outside-top-level] - ported shell only.

    fields, patches = shell_supports(path)
    mesh = meshers.generate_intersection(
        fields,
        bounds=(-5.25, 5.25, -5.25, 5.25, -0.25, 5.25),
        cells=(cells, cells, cells // 2),
        snap=0,
        optimize_passes=0,
    )
    return _tagged(mesh, patches)


def implicit_cross_bores(path: Path, cells: int) -> meshers.Mesh:
    """Mesh the analytic cylinder exteriors inside the box and recover the STEP face IDs.

    Returns:
        Tet4 mesh with the four trimmed bore patches distinguished.
    """
    fields = _cross_fields()
    bores = {k: fields[k] for k in ("x_bore", "z_bore")}
    mesh = meshers.generate_intersection(
        bores,
        bounds=(-HALF_WIDTH, HALF_WIDTH) * 3,
        cells=cells,
        snap=0,
        optimize_passes=0,
    )
    return _tagged(mesh, _cross_patches(path), box_caps=True)


def adapt_seed(path: Path, case: dict) -> meshers.Mesh:
    """Load a pinned physical seed and adapt its Tet4s against the fixture boundaries.

    Returns:
        Adapted mesh with restored CAD tags and a record of the seed size.

    Raises:
        ValueError: The supplied seed digest disagrees with the archive.
    """
    seed_file = Path(case["seed_file"])
    if sha256(seed_file.read_bytes()).hexdigest() != case["seed_sha256"]:
        msg = "Unexpected seed digest"
        raise ValueError(msg)
    with np.load(seed_file, allow_pickle=False) as data:
        seed = meshers.Mesh(data["points"], data["cells"], data["surface"], data["tags"], (), {})
    return adapt_mesh(path, case, seed)


def adapt_mesh(path: Path, case: dict, seed: meshers.Mesh) -> meshers.Mesh:
    """Adapt a physically tagged Tet4 mesh against the fixture surfaces.

    Returns:
        Adapted mesh with the original CAD face tags.
    """
    if path.stem == "cross-bores":
        fields = _cross_fields()
        patches = _cross_patches(path)
    elif path.stem == "ported-shell":
        from cad_ported_shell import shell_supports  # ruff: ignore[import-outside-top-level] - ported shell only.

        fields, patches = shell_supports(path)
    else:
        solid, faces = read_solid(path)
        _, origins, normals = _supports(solid, faces)
        fields = {
            f"face{i + 1}": _plane_field(p, n)
            for i, (p, n) in enumerate(zip(origins, normals, strict=True))
        }
        patches = {(i, 0): i + 1 for i in range(len(faces))}
    masks = np.zeros(len(seed.points), dtype=np.uint32)
    for (support, _), tag in patches.items():
        np.bitwise_or.at(
            masks,
            seed.surface[seed.boundary_tags == tag].ravel(),
            np.uint32(1 << support),
        )
    bounds = np.column_stack((seed.points.min(axis=0), seed.points.max(axis=0))).ravel()
    mesh = meshers.adapt_intersection(
        seed,
        fields,
        bounds=bounds,
        constraint_masks=masks,
        **case["adapt"],
    )
    mesh = _tagged(mesh, patches)
    mesh.diagnostics["seed_tetrahedra"] = len(seed.tetrahedra)
    mesh.diagnostics["seed_nodes"] = len(seed.points)
    return mesh


def face_areas(path: Path, mesh: meshers.Mesh) -> dict:
    """Measure each trimmed CAD face and the triangles carrying its original tag.

    Returns:
        Mesh and OCC areas in square millimetres, keyed by face tag.
    """
    _, faces = read_solid(path)
    tri = mesh.points[mesh.surface]
    areas = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1) / 2
    measured = np.bincount(mesh.boundary_tags, weights=areas, minlength=len(faces) + 1)
    result = {}
    for tag, face in enumerate(faces, 1):
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face, props)
        result[tag] = {"cad": props.Mass(), "mesh": float(measured[tag])}
    return result


def _four_arcs(seam: np.ndarray) -> tuple[list[int], bool]:
    neighbors: dict[int, list[int]] = defaultdict(list)
    for a, b in seam.tolist():
        neighbors[a].append(b)
        neighbors[b].append(a)
    tips = [node for node, adjacent in neighbors.items() if len(adjacent) == 4]  # ruff: ignore[magic-value-comparison] - four curves meet at each tangency.
    if len(tips) != 2 or any(len(adjacent) not in {2, 4} for adjacent in neighbors.values()):  # ruff: ignore[magic-value-comparison] - two four-way junctions.
        return tips, False
    used = 0
    start, end = tips
    for first in neighbors[start]:
        previous, node = start, first
        used += 1
        while node not in tips:
            a, b = neighbors[node]
            previous, node = node, b if a == previous else a
            used += 1
        if node != end:
            return tips, False
    return tips, used == len(seam)


def crossing_seams(path: Path, mesh: meshers.Mesh) -> dict:  # ruff: ignore[too-many-locals] - evaluate the two analytic intersection curves.
    """Check the two ellipse-shaped creases and both four-way junctions.

    Returns:
        Connectivity counts and sampled distances in millimetres.
    """
    patches = _cross_patches(path)
    xwall = np.isin(mesh.boundary_tags, [patches[BOX_FACES, sign] for sign in (-1, 1)])
    zwall = np.isin(mesh.boundary_tags, [patches[BOX_FACES + 1, sign] for sign in (-1, 1)])
    edges = np.sort(mesh.surface[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    owners = np.lexsort(edges.T).reshape(-1, 2)
    a, b = owners.T // 3
    seam = edges[owners[(xwall[a] & zwall[b]) | (zwall[a] & xwall[b]), 0]]
    if not len(seam):
        return {"edges": 0, "four_way_junctions": 0, "topology_match": False}
    ids = np.unique(seam)
    endpoints = mesh.points[seam]
    xyz = np.vstack((mesh.points[ids], endpoints.mean(axis=1)))
    # Project onto each ellipse by its polar angle. Either point is on exact CAD.
    forward = []
    analytic = []
    theta = np.linspace(0, 2 * np.pi, 721)[:-1]
    for sign in (-1, 1):
        angle = np.arctan2(xyz[:, 1], (xyz[:, 0] + sign * xyz[:, 2]) / 2)
        projected = RADIUS * np.column_stack((np.cos(angle), np.sin(angle), sign * np.cos(angle)))
        forward.append(np.linalg.norm(xyz - projected, axis=1))
        analytic.extend(
            RADIUS * np.column_stack((np.cos(theta), np.sin(theta), sign * np.cos(theta))),
        )
    origin = endpoints[:, 0]
    segment = endpoints[:, 1] - origin
    length2 = np.sum(segment**2, axis=1)
    reverse = 0.0
    for samples in np.array_split(analytic, 24):
        delta = samples[:, None] - origin
        t = np.clip(np.einsum("nei,ei->ne", delta, segment) / length2, 0, 1)
        reverse = max(
            reverse,
            float(np.linalg.norm(delta - t[:, :, None] * segment, axis=2).min(axis=1).max()),
        )
    junction_ids, topology = _four_arcs(seam)
    junctions = mesh.points[junction_ids]
    tips = np.array([[0, -RADIUS, 0], [0, RADIUS, 0]])
    tip_error = (
        float(np.linalg.norm(tips[:, None] - junctions, axis=2).min(axis=1).max())
        if topology
        else None
    )
    return {
        "edges": len(seam),
        "four_way_junctions": len(junctions),
        "topology_match": bool(topology),
        "junction_error_mm": tip_error,
        "sampled_mesh_to_ellipse_mm": float(np.minimum(*forward).max()),
        "sampled_ellipse_to_mesh_mm": reverse,
        "samples_per_ellipse": len(theta),
    }


def check_features(path: Path, mesh: meshers.Mesh, case: dict, geometry: dict) -> None:
    """Apply the requested feature tolerances after the topology audit."""
    if "face_area_limit" in case:
        geometry["face_areas_mm2"] = areas = face_areas(path, mesh)
        if max(abs(a["mesh"] / a["cad"] - 1) for a in areas.values()) > case["face_area_limit"]:
            geometry["status"] = "outside_face_area_tolerance"
    if "thickness_tolerance_mm" in case:
        from cad_ported_shell import thickness  # ruff: ignore[import-outside-top-level] - ported shell only.

        geometry["radial_wall"] = wall = thickness(path, mesh)
        if (
            wall["complete"] != wall["rays"]
            or max(abs(wall[k] - wall["exact_mm"]) for k in ("minimum_mm", "maximum_mm"))
            > case["thickness_tolerance_mm"]
        ):
            geometry["status"] = "outside_wall_thickness_tolerance"
    if "cross_seam_limit_mm" in case:
        geometry["crossing_seams"] = seams = crossing_seams(path, mesh)
        if (
            not seams["topology_match"]
            or max(
                seams["junction_error_mm"],
                seams["sampled_mesh_to_ellipse_mm"],
                seams["sampled_ellipse_to_mesh_mm"],
            )
            > case["cross_seam_limit_mm"]
        ):
            geometry["status"] = "outside_crossing_seam_tolerance"
