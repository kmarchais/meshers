# Copyright (c) 2026 Kevin Marchais

"""Sample both sides of finite revolved faces on solver-read quadratic grids."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import TYPE_CHECKING
from unittest.mock import patch

import cad_sleeve_quadratic as sleeve
import cad_sleeve_transfer as transfer
import cad_tube_quadratic as quad
import meshers
import numpy as np
from cad_hex8 import _read_grid  # ruff: ignore[import-private-name] - read back the solver grid with the shared VTKHDF reader.
from cad_sleeve_pressure import MAX_COMPLIANCE_ERROR, MAX_RELATIVE_RESIDUAL
from cad_sleeve_sector import prototype, tube
from cad_tube_quadratic import _shape  # ruff: ignore[import-private-name] - use the same quadratic basis and quadrature as the reference solver.
from meshers import _cad_revolution as cad_reader  # ruff: ignore[import-private-name] - use the native revolution reader for the controlled benchmark.
from meshers._cad_import import _read_shape  # ruff: ignore[import-private-name] - recover the original, unsewn CAD face trims.
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from OCP.TopAbs import TopAbs_FACE
from pueue_progress import Job
from scipy.spatial import cKDTree
from test_cad_revolution import _offset_bore, _write, ocp, primitives  # ruff: ignore[import-private-name] - use the regression fixture and its STEP writer.

from tools.cad_benchmark import _configuration, _digest  # ruff: ignore[import-private-name] - reuse the archived benchmark configuration and fixture hashes.
from tools.performance_worker import cell_geometry

if TYPE_CHECKING:
    from OCP.TopoDS import TopoDS_Face

CONCENTRIC_TOL_MM = 1e-7
FULL_TURN_TOL_RAD = 1e-7
CONVERGENCE_LEVELS = 3

CORPUS = Path("benchmarks/cad/corpus")


def lattice(n: int) -> np.ndarray:
    """Return barycentric samples on the triangle with n divisions per edge."""
    return np.array([(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]) / n


def segment_distance(xyz: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return distances to the finite generator segment in radius-height coordinates."""
    rz = np.stack((np.linalg.norm(xyz[..., :2], axis=-1), xyz[..., 2]), axis=-1)
    delta = b - a
    t = np.clip((rz - a) @ delta / (delta @ delta), 0, 1)
    return np.linalg.norm(rz - a - t[..., None] * delta, axis=-1)


def _patch_distances(patches: np.ndarray, targets: np.ndarray) -> np.ndarray:
    b = np.full((len(patches), 3), 1 / 3)
    for _ in range(5):
        shape, grad = _shape(b, quad.TRI_EDGES)
        residual = targets - np.einsum("ni,nij->nj", shape, patches)
        jac = patches.transpose(0, 2, 1) @ grad
        u, v = jac[:, :, 0], jac[:, :, 1]
        normal = np.cross(u, v)
        denom = np.maximum(np.sum(normal * normal, axis=1), 1e-300)
        b[:, 1] += np.clip(np.sum(np.cross(residual, v) * normal, axis=1) / denom, -1, 1)
        b[:, 2] += np.clip(np.sum(np.cross(u, residual) * normal, axis=1) / denom, -1, 1)
        b[:, 0] = 1 - b[:, 1:].sum(axis=1)
    np.maximum(b, 0, out=b)
    b /= b.sum(axis=1)[:, None]
    return np.linalg.norm(
        targets - np.einsum("ni,nij->nj", _shape(b, quad.TRI_EDGES)[0], patches),
        axis=1,
    )


def _edge_distances(patches: np.ndarray, targets: np.ndarray, best: np.ndarray) -> np.ndarray:
    for k, (i, j) in enumerate(quad.TRI_EDGES):
        a, end, mid = patches[:, i], patches[:, j], patches[:, k + 3]
        curvature = 2 * (end + a - 2 * mid)
        linear = end - a - curvature
        t = np.full((len(patches), 1), 0.5)
        for _ in range(5):
            residual = targets - (a + t * (linear + t * curvature))
            tangent = linear + 2 * t * curvature
            t = np.clip(
                t
                + np.sum(residual * tangent, axis=1, keepdims=True)
                / np.maximum(np.sum(tangent * tangent, axis=1, keepdims=True), 1e-300),
                0,
                1,
            )
        best = np.minimum(
            best,
            np.linalg.norm(targets - (a + t * (linear + t * curvature)), axis=1),
        )
    return best


def reverse(
    cad: np.ndarray,
    triangles: np.ndarray,
    tree: cKDTree,
    centers: np.ndarray,
    radii: np.ndarray,
) -> float:
    # The quadratic Bezier control hull lies inside this bounding sphere.
    # A vertex on the nearest-center face supplies an initial upper bound.
    """Return the largest sampled CAD-to-quadratic-patch distance."""
    _, ids = tree.query(cad)
    upper = np.linalg.norm(cad - triangles[ids, 0], axis=1)
    groups = tree.query_ball_point(cad, upper + radii.max())
    source = np.repeat(np.arange(len(cad)), [len(group) for group in groups])
    ids = np.concatenate(groups).astype(int)
    keep = np.linalg.norm(cad[source] - centers[ids], axis=1) <= upper[source] + radii[ids] + 1e-12
    source, ids = source[keep], ids[keep]
    patches, targets = triangles[ids], cad[source]
    best = _patch_distances(patches, targets)
    best = _edge_distances(patches, targets, best)
    np.minimum.at(upper, source, best)
    return upper.max()


def trimmed_profile(face: TopoDS_Face) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the local frame and the ends of the trimmed generator.

    Raises:
        ValueError: Annular rims are nonconcentric or a face spans less than a full turn.
    """
    surface = BRepAdaptor_Surface(face)
    if surface.GetType().name == "GeomAbs_Plane":
        first, second = [
            BRepAdaptor_Curve(cad_reader.TopoDS.Edge_s(edge)).Circle()
            for edge in cad_reader.index_shapes(face, cad_reader.TopAbs_EDGE)
        ]
        axis = first.Axis()
        origin = np.array(axis.Location().Coord())
        radial = np.array(first.Position().XDirection().Coord())
        ends = np.array([(first.Radius(), 0), (second.Radius(), 0)])
        if first.Location().Distance(second.Location()) > CONCENTRIC_TOL_MM:
            msg = "Nonconcentric annular trims"
            raise ValueError(msg)
    else:
        axis = {
            "GeomAbs_Cylinder": lambda: surface.Cylinder().Axis(),
            "GeomAbs_Cone": lambda: surface.Cone().Axis(),
            "GeomAbs_SurfaceOfRevolution": surface.AxeOfRevolution,
        }[surface.GetType().name]()
        origin = np.array(axis.Location().Coord())
        direction = np.array(axis.Direction().Coord())
        u0 = surface.FirstUParameter()
        if abs(surface.LastUParameter() - u0 - math.tau) > FULL_TURN_TOL_RAD:
            msg = "Incomplete revolved face"
            raise ValueError(msg)
        endpoints = (
            np.array([
                surface.Value(u0, v).Coord()
                for v in (surface.FirstVParameter(), surface.LastVParameter())
            ])
            - origin
        )
        heights = endpoints @ direction
        spokes = endpoints - heights[:, None] * direction
        radial = spokes[0] / np.linalg.norm(spokes[0])
        ends = np.column_stack((np.linalg.norm(spokes, axis=1), heights))
    direction = np.array(axis.Direction().Coord())
    frame = np.array([radial, np.cross(direction, radial), direction]).T
    return origin, frame, ends


def _occ_distance(point: np.ndarray, face: TopoDS_Face, message: str) -> float:
    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
    query = BRepExtrema_DistShapeShape(vertex, face)
    if not query.IsDone():
        raise RuntimeError(message)
    return query.Value()


def _patch_spheres(triangles: np.ndarray) -> tuple[np.ndarray, np.ndarray, cKDTree]:
    i, j = quad.TRI_EDGES.T
    controls = np.concatenate(
        (triangles[:, :3], 2 * triangles[:, 3:] - (triangles[:, i] + triangles[:, j]) / 2),
        axis=1,
    )
    centers = controls.mean(axis=1)
    radii = np.linalg.norm(controls - centers[:, None], axis=-1).max(axis=1)
    tree = cKDTree(centers)
    return centers, radii, tree


def _cad_samples(
    n: int,
    rims: list[BRepAdaptor_Curve],
    frame: np.ndarray,
    origin: np.ndarray,
    ends: tuple[np.ndarray, np.ndarray],
) -> np.ndarray:
    a, b = ends
    angles = np.arange(8 * n) * math.tau / (8 * n)
    rz = a + np.linspace(0, 1, n + 1)[:, None] * (b - a)
    cad = np.stack(
        np.broadcast_arrays(
            rz[:, 0, None] * np.cos(angles),
            rz[:, 0, None] * np.sin(angles),
            rz[:, 1, None],
        ),
        axis=-1,
    ).reshape(-1, 3)
    raw_edges = np.array([
        rim.Value(t).Coord()
        for rim in rims
        for t in np.linspace(rim.FirstParameter(), rim.LastParameter(), 8 * n + 1)
    ])
    return np.vstack((cad, (raw_edges - origin) @ frame))


def _rim_curves(face: TopoDS_Face) -> list[BRepAdaptor_Curve]:
    return [
        BRepAdaptor_Curve(cad_reader.TopoDS.Edge_s(edge))
        for edge in cad_reader.index_shapes(face, cad_reader.TopAbs_EDGE)
    ]


def _sample_face(  # ruff: ignore[too-many-locals] - retain face-local sampling and OCC witness data across refinement levels.
    face: TopoDS_Face,
    world_triangles: np.ndarray,
    scale: float,
    segment: int,
) -> dict[str, object]:
    origin, frame, (a, b) = trimmed_profile(face)
    rims = _rim_curves(face)
    spline_trim = any(r.GetType().name == "GeomAbs_BSplineCurve" for r in rims)
    edge_cache = {}
    triangles = (world_triangles - origin) @ frame
    exact_checks = []
    centers, radii, tree = _patch_spheres(triangles)

    def forward_distance(n: int) -> tuple[float, float]:
        basis = _shape(lattice(n), quad.TRI_EDGES)[0]
        forward = -1
        for group in np.array_split(triangles, 1 + len(triangles) // 64):
            samples = basis @ group
            distances = segment_distance(samples, a, b)
            if spline_trim:
                # Use the trimmed OCC face in the end bands of the IGES
                # walls whose 3D boundary curves are rational splines.
                rz = np.stack(
                    (np.linalg.norm(samples[..., :2], axis=-1), samples[..., 2]),
                    axis=-1,
                )
                along = ((rz - a) @ (b - a)) / np.linalg.norm(b - a)
                near = (along < 0.002 * scale) | (along > np.linalg.norm(b - a) - 0.002 * scale)
                for k, sample in zip(*np.nonzero(near), strict=True):
                    point = samples[k, sample] @ frame.T + origin
                    key = tuple(point.round(12))
                    if key not in edge_cache:
                        edge_cache[key] = _occ_distance(point, face, "Trimmed wall distance failed")
                    distances[k, sample] = edge_cache[key]
            index = np.unravel_index(distances.argmax(), distances.shape)
            if distances[index] > forward:
                forward = distances[index]
                worst = samples[index] @ frame.T + origin
        return forward, _occ_distance(worst, face, "Trimmed face distance failed")

    levels = []
    for n in (4, 8, 16, 32, 64):
        forward, witness = forward_distance(n)
        exact_checks.append(witness)
        cad = _cad_samples(n, rims, frame, origin, (a, b))
        backward = max(
            reverse(chunk, triangles, tree, centers, radii)
            for chunk in np.array_split(cad, 1 + len(cad) // 512)
        )
        levels.append({
            "n": n,
            "cad_samples": len(cad),
            "forward_mm": forward,
            "reverse_mm": backward,
        })
        if len(levels) >= CONVERGENCE_LEVELS:
            values = np.array([
                [v["forward_mm"], v["reverse_mm"]] for v in levels[-CONVERGENCE_LEVELS:]
            ])
            if np.abs(np.diff(values, axis=0)).max() <= 0.0001 * scale:
                break
    return {
        "segment": segment,
        "occ_forward_witness_mm": exact_checks,
        "levels": levels,
        "converged": bool(np.abs(np.diff(values, axis=0)).max() <= 0.0001 * scale),
        "within_tolerance": bool(max(forward, backward) <= 0.002 * scale),
    }


def audit(  # ruff: ignore[too-many-arguments, too-many-positional-arguments] - the paired coordinate arrays, labels and CAD profile are inputs to the face audit.
    world: np.ndarray,
    xyz: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    profile: np.ndarray,
    scale: float,
    path: Path,
) -> tuple[dict[int, dict], dict[int, int]]:
    """Return the boundary error by face and the profile-to-tag mapping.

    Raises:
        ValueError: Two face labels match the same patch or a profile segment is missing.
    """
    raw = cad_reader.index_shapes(_read_shape(path), TopAbs_FACE)
    segments = list(zip(profile, np.roll(profile, -1, axis=0), strict=True))
    mapped, rows = {}, {}
    for tag in np.unique(tags):
        triangles = xyz[faces[tags == tag]]
        segment = int(np.argmin([segment_distance(triangles, a, b).max() for a, b in segments]))
        if segment in mapped:
            msg = "Duplicate physical patch"
            raise ValueError(msg)
        mapped[segment] = int(tag)
        face = cad_reader.TopoDS.Face_s(raw.FindKey(int(tag)))
        rows[int(tag)] = _sample_face(face, world[faces[tags == tag]], scale, segment)
    if len(mapped) != len(profile):
        msg = "Missing physical patch"
        raise ValueError(msg)
    return rows, mapped


def seam_bounds(
    path: Path,
    points: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    tolerance: float,
) -> dict[str, float]:
    """Bound each returned quadratic seam chain against its original straight trim.

    Returns:
        Maximum trim deviation for each original face with a straight seam.

    Raises:
        ValueError: A quadratic trim chain is missing or has a gap.
    """
    raw_faces = cad_reader.index_shapes(_read_shape(path), TopAbs_FACE)
    bounds = {}
    for tag in np.unique(tags):
        face = cad_reader.TopoDS.Face_s(raw_faces.FindKey(int(tag)))
        patch_faces = faces[tags == tag]
        edges = np.concatenate([patch_faces[:, [i, (i + 1) % 3, i + 3]] for i in range(3)])
        xyz = points[edges]
        xyz[:, 2] = 2 * xyz[:, 2] - 0.5 * (xyz[:, 0] + xyz[:, 1])
        for curve in _rim_curves(face):
            if curve.IsClosed():
                continue
            a, b = [
                np.array(curve.Value(t).Coord())
                for t in (curve.FirstParameter(), curve.LastParameter())
            ]
            delta = b - a
            t = np.clip((xyz - a) @ delta / (delta @ delta), 0, 1)
            err = np.linalg.norm(xyz - a - t[:, :, None] * delta, axis=2).max(axis=1)
            select = err <= tolerance
            if not np.any(select):
                msg = f"No quadratic seam edges on original face {tag}"
                raise ValueError(msg)
            intervals = np.sort(t[select, :2], axis=1)
            intervals = intervals[np.argsort(intervals[:, 0])]
            gap = max(
                intervals[0, 0],
                1 - intervals[:, 1].max(),
                np.max(intervals[1:, 0] - np.maximum.accumulate(intervals[:-1, 1]), initial=0),
            )
            if gap * np.linalg.norm(delta) > tolerance:
                msg = f"Incomplete quadratic seam on original face {tag}"
                raise ValueError(msg)
            bounds[str(tag)] = max(bounds.get(str(tag), 0.0), float(err[select].max()))
    return bounds


def _generate(
    path: Path,
    size: float,
    route: str,
    row: dict,
) -> tuple[meshers.Mesh, float]:
    start = perf_counter()
    if route.startswith("gmsh"):
        opts = {}
        if route == "gmsh-sewn":
            trims, repair = {}, {}
            opts.update(
                prepare=lambda g: trims.update(sleeve.sew_sleeve(g, repair)),
                audit=lambda g: sleeve.check_seams(g, repair, trims),
            )
        arrays = quad.gmsh_quadratic(path, size, **opts)
    elif route == "baseline":
        with patch.object(cad_reader, "close_seam_phases", return_value=None):
            mesh = meshers.generate_cad(path, method="revolution", order=2, size=size)
        arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    else:
        mesh = (
            prototype(path, reindex=True, audit={}, method="revolution", order=2, size=size)
            if route == "sector"
            else meshers.generate_cad(path, method="revolution", order=2, size=size)
        )
        arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    row["generation_s"] = perf_counter() - start
    start = perf_counter()
    if route in {"baseline", "public"}:
        row["native_diagnostics"] = mesh.diagnostics
    else:
        mesh = meshers.Mesh(*arrays, tuple(np.empty((0, 2), int) for _ in range(3)), {})
    return mesh, start


def _read_back(
    folder: Path,
    mesh: meshers.Mesh,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    for name in ("volume", "surface"):
        out = folder / f"{name}.vtkhdf"
        mesh.write_vtkhdf(out, surface=name == "surface")
        _, points, connectivity, data = _read_grid(out, quadratic=True)
        np.testing.assert_array_equal(points, mesh.points)
        if name == "volume":
            xyz, cells = points, connectivity
            np.testing.assert_array_equal(cells, mesh.tetrahedra)
        else:
            np.testing.assert_array_equal(connectivity, mesh.surface)
            np.testing.assert_array_equal(data, mesh.boundary_tags)
    return xyz, cells, connectivity, data


def _check_budget(path: Path, size: float, cells: np.ndarray, row: dict) -> None:
    budget = len(cells)
    limited = meshers.generate_cad(
        path,
        method="revolution",
        order=2,
        size=size,
        max_tetrahedra=budget,
    )
    np.testing.assert_array_equal(limited.tetrahedra, cells)
    try:
        meshers.generate_cad(
            path,
            method="revolution",
            order=2,
            size=size,
            max_tetrahedra=budget - 1,
        )
    except (ValueError, RuntimeError) as exc:
        if "budget" not in str(exc) and "max_tetrahedra" not in str(exc):
            raise
        row["rejected_budget"] = budget - 1
    else:
        msg = "Exceeded the final cell budget"
        raise ValueError(msg)


def _stepped_pressure(
    arrays: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    mapped: dict[int, int],
    row: dict,
) -> dict:
    result = transfer.pressure(*arrays, mapped)
    ref = json.loads((CORPUS / "2026-12-01-sleeve-transfer.json").read_text())["reference"]
    target, allowance = ref["compliance"][-1], ref["allowance"]
    error = (abs(result["compliance"] - target) + allowance) / (target - allowance)
    row.update(
        pressure_error=error,
        residual=result["residual"],
        pressure_pass=bool(
            error <= MAX_COMPLIANCE_ERROR and result["residual"] <= MAX_RELATIVE_RESIDUAL,
        ),
    )
    return result


def _tube_pressure(
    arrays: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    inner: float,
    scale: float,
    row: dict,
) -> dict:
    with patch.multiple(
        tube,
        INNER=inner * scale,
        OUTER=4 * scale,
        HEIGHT=3 * scale,
        RESIDUAL_ATOL=tube.RESIDUAL_ATOL * scale**2,
        CG_ATOL=tube.CG_ATOL * scale**2,
    ):
        result = quad.solve_tube(*arrays)
    row.update(
        pressure_error=result["relative_error"],
        residual_n=result["absolute_residual_n"],
        pressure_pass=result["accepted"],
    )
    return result


def _check_native(
    mesh: meshers.Mesh,
    arrays: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    row: dict,
) -> None:
    xyz, cells, connectivity, data = arrays
    row["mesh_sha256"] = [
        hashlib.sha256(array.tobytes()).hexdigest() for array in (xyz, cells, connectivity, data)
    ]
    tetra = xyz[cells[:, :4]]
    det = np.linalg.det(tetra[:, 1:] - tetra[:, :1])
    edge2 = np.sum(
        (tetra[:, quad.TET_EDGES[:, 0]] - tetra[:, quad.TET_EDGES[:, 1]]) ** 2,
        axis=2,
    )
    row["minimum_corner_edge_mm"] = np.sqrt(edge2.min())
    np.testing.assert_allclose(det.sum() / 6, mesh.diagnostics["linear_volume"], rtol=1e-12)
    np.testing.assert_allclose(
        ((12 / edge2.sum(axis=1)) ** 1.5 * det / 2).min(),
        mesh.diagnostics["minimum_mmg_quality"],
        rtol=1e-5,
    )


def run(  # ruff: ignore[too-many-arguments, too-many-locals, too-many-positional-arguments] - the archived fixture tuple supplies the geometry, route and output record.
    folder: Path,
    ext: str,
    angle: float | None,
    inner: float,
    scale: float,
    route: str,
    row: dict[str, object],
) -> None:
    """Record geometry and pressure checks for one CAD fixture and meshing route.

    Raises:
        ValueError: The physical patch labels differ from the archived CAD order.
    """
    stepped = angle is None
    if stepped:
        path = CORPUS / f"oblique-transfer.{ext}"
        profile = transfer.PROFILE
        turn = gp_Trsf()
        turn.SetRotation(gp_Ax1(gp_Pnt(3, -1, 2), gp_Dir(1, 2, -3)), 0.81)
        inverse = turn.Inverted()
        size = 1.125 if route.startswith("gmsh") else 0.9375
    else:
        _, frames = _offset_bore(0, angle)
        outer, bore = [
            primitives.BRepPrimAPI_MakeCylinder(frame, r * scale, 3 * scale).Shape()
            for frame, r in zip(frames, (4, inner), strict=True)
        ]
        path = folder / "tube.step"
        if route != "public":
            _write(ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(outer, bore).Shape(), path)
        profile = np.array([(inner, 0), (4, 0), (4, 3), (inner, 3)]) * scale
        size = 0.75 * scale
    row.update(input_sha256=_digest(path), size_mm=size, distance_limit_mm=0.002 * scale)
    mesh, start = _generate(path, size, route, row)
    xyz, cells, connectivity, data = _read_back(folder, mesh)
    faces, tags = quad.quadratic_exterior(xyz, cells, connectivity, data)
    row.update(
        volume_mm3=cell_geometry(xyz[cells]).sum(),
        cells=len(cells),
        io_validity_s=perf_counter() - start,
    )
    if route in {"public", "baseline"}:
        _check_native(mesh, (xyz, cells, connectivity, data), row)
    if route == "public":
        np.testing.assert_allclose(row["volume_mm3"], mesh.diagnostics["volume"], rtol=1e-12)
        row["original_trim_bound_mm"] = seam_bounds(
            path,
            xyz,
            faces,
            tags,
            5e-8 if stepped else 1e-10 * scale,
        )
        _check_budget(path, size, cells, row)
    world = xyz
    if stepped:
        xyz = np.array([gp_Pnt(*point).Transformed(inverse).Coord() for point in xyz])
    else:
        frame = frames[0]
        xyz = (xyz - frame.Location().Coord()) @ np.array([
            v.Coord() for v in (frame.XDirection(), frame.YDirection(), frame.Direction())
        ]).T
    start = perf_counter()
    row["faces"], mapped = audit(world, xyz, faces, tags, profile, scale, path)
    expected = list(range(1, 8)) if stepped else [3, 1, 2, 4]
    if [mapped[i] for i in range(len(profile))] != expected:
        msg = "Physical patch labels differ from archived CAD order"
        raise ValueError(msg)
    row["face_audit_s"] = perf_counter() - start
    arrays = xyz, cells, faces, tags
    result = (
        _stepped_pressure(arrays, mapped, row)
        if stepped
        else _tube_pressure(arrays, inner, scale, row)
    )
    if route in {"baseline", "public"}:
        row.update(
            nodes=len(xyz),
            free_dofs=result["free_dofs"],
            assembly_s=result["assembly_s" if stepped else "assembly_seconds"],
            solve_s=result["solve_s" if stepped else "solve_seconds"],
            process_peak_rss_bytes=result[
                "peak_rss_bytes" if stepped else "process_peak_rss_bytes"
            ],
        )


def main() -> None:
    """Record the face-distance and pressure checks for each fixture.

    Raises:
        ValueError: A public fixture fails its checks or changes a previously passing mesh.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--public-phase", action="store_true")
    public = parser.parse_args().public_phase
    cases = [(ext, None, 2, 1) for ext in ("step", "iges")] + [
        ("step", angle, inner, scale)
        for angle, inner, scale in [
            (0.717, 2, 1),
            (1.21e-9, 2, 1),
            (-2.5 * math.tau / 34, 3.8, 1),
            (math.tau - 1e-7, 2, 1),
            (0.717, 2, 0.5),
            (0.717, 2, 2),
        ]
    ]
    if public:
        cases.extend([("step", 1.21e-9, r, s) for r, s in [(3.8, 1), (2, 0.5), (2, 2)]])
    trials = [
        (case, route)
        for case in cases
        for route in (
            ["baseline", "public"]
            if public
            else ["native", "sector", "gmsh", "gmsh-sewn"]
            if case[0] == "iges"
            else ["native", "sector", "gmsh"]
        )
    ]
    filename = "2026-12-01-sleeve-public.json" if public else "2026-12-01-sleeve-faces.json"
    report = {"configuration": _configuration(), "runs": []}
    config = report["configuration"]
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config.pop("gmsh_sweep")
    config.pop("gmsh_algorithm_3d")
    config["gmsh_options"].update({"Mesh.ElementOrder": 2, "Mesh.Algorithm3D": 1})
    config["script_sha256"][str(Path(__file__).relative_to(Path.cwd()))] = _digest(Path(__file__))
    with TemporaryDirectory() as tmp, Job(parts=["audit"]) as job, job.part("audit") as part:
        for i, ((ext, angle, inner, scale), route) in enumerate(trials):
            row = {"ext": ext, "angle": angle, "inner": inner, "scale": scale, "route": route}
            part.update(
                i / len(trials),
                f"{route} {ext} face audit",
                case=i + 1,
                scale=scale,
                force=True,
            )
            try:
                run(Path(tmp), ext, angle, inner, scale, route, row)
            except Exception as exc:  # ruff: ignore[blind-except] - archive third-party failures per trial.
                row["failure"] = str(exc)
            report["runs"].append(row)
            (CORPUS / filename).write_text(json.dumps(report, indent=2) + "\n")
        part.update(1, "Finished face audits", cases=len(trials), force=True)
    if public:
        for before, after in zip(report["runs"][::2], report["runs"][1::2], strict=True):
            if (
                before.get("failure")
                or before["input_sha256"] != after["input_sha256"]
                or after.get("failure")
                or not after["pressure_pass"]
                or not all(
                    f["within_tolerance"] and f["converged"] for f in after["faces"].values()
                )
            ):
                msg = (
                    f"Public fixture failed: {after['ext']} {after['angle']} {after.get('failure')}"
                )
                raise ValueError(
                    msg,
                )
            if before.get("pressure_pass") and before["mesh_sha256"] != after["mesh_sha256"]:
                msg = "A passing control changed coordinates, connectivity or tags"
                raise ValueError(msg)


if __name__ == "__main__":
    main()
