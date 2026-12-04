# Copyright (c) 2026 Kevin Marchais

"""Experimental per-rim rotation and solver-side checks for straight sleeve generators."""

from __future__ import annotations

import math
import sys
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from typing import TYPE_CHECKING
from unittest.mock import patch

import meshers
import numpy as np
from cad_tube_quadratic import TET_EDGES, _shape, quadratic_exterior  # ruff: ignore[import-private-name] - use the same quadratic basis and quadrature as the reference solver.
from meshers import _cad_revolution as cad  # ruff: ignore[import-private-name] - use the native revolution reader for the controlled benchmark.
from meshers._cad_import import _read_shape  # ruff: ignore[import-private-name] - recover the original, unsewn CAD face trims.
from meshers._cad_revolution import _axis, _generators, _revolved_face, _spoke  # ruff: ignore[import-private-name] - replay the native meridian extraction used in the phase experiment.
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.TopAbs import TopAbs_FACE
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from tools.performance_worker import cell_geometry

if TYPE_CHECKING:
    from meshers._cad_revolution import _Meridian
    from OCP.gp import gp_Ax2, gp_Pnt


MERIDIAN_MATCH_TOL_MM = 1e-8
RIM_SPREAD_TOL_MM = 1e-10
POSITIVE_ANGLE_TOL_RAD = 1e-8
SECTOR_INDEX_TOL = 1e-7
CUT_TOL_MM = 1e-9
TRIM_TOL_MM = 5e-8


def _report(*values: object) -> None:
    """Write one phase diagnostic to the replay log."""
    print(*values, file=sys.stdout)  # ruff: ignore[print] - the CLI emits its diagnostics on stdout.


def constraints_for(path: Path) -> tuple[gp_Ax2, dict[int, list[tuple[int, gp_Pnt]]]]:
    """Return the revolution frame and the original trim endpoints incident on each rim."""
    solid, faces = cad.read_solid(path)
    edges = cad.index_shapes(solid, cad.TopAbs_EDGE)
    raw_faces = cad.index_shapes(_read_shape(path), TopAbs_FACE)
    frame, _, sectors = _generators(faces, edges)
    constraints = {}
    _report(path.name, "global seam angles", sectors)
    for tag, face in enumerate(faces, 1):
        if _axis(cad.BRepAdaptor_Surface(face)) is None:
            continue
        curve, rims = _revolved_face(face, edges)
        raw_face = cad.TopoDS.Face_s(raw_faces.FindKey(tag))
        ends = []
        for shape in cad.index_shapes(raw_face, cad.TopAbs_EDGE):
            edge = BRepAdaptor_Curve(cad.TopoDS.Edge_s(shape))
            if not edge.IsClosed():
                ends.append([edge.Value(t) for t in (edge.FirstParameter(), edge.LastParameter())])
        for rim, t in zip(rims, [curve.FirstParameter(), curve.LastParameter()], strict=True):
            endpoint = curve.Value(t)
            for pair in ends:
                point = min(pair, key=endpoint.Distance)
                constraints.setdefault(rim, []).append((tag, point))
    return frame, constraints


def inspect(path: Path) -> None:
    """Print the angular and spatial separation between shared trim endpoints."""
    frame, constraints = constraints_for(path)
    for rim, endpoints in constraints.items():
        for (i, p), (j, q) in combinations(endpoints, 2):
            spoke = _spoke(frame, p)
            angle = spoke.Angle(_spoke(frame, q))
            _report(
                f"rim {rim}, faces {i}/{j}, gap {p.Distance(q):.12g} mm, phase {angle:.12g} rad",
            )


generate = meshers.generate_cad


def _section_graph(ids: np.ndarray, cells: np.ndarray, count: int) -> csr_matrix:
    edges = ids[cells[:, TET_EDGES]].reshape(-1, 2)
    a, b = np.unique(np.sort(edges, axis=1), axis=0).T
    keep = a != b
    a, b = a[keep], b[keep]
    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(count, count))
    return laplacian(graph + graph.T).tocsr()


def section_angles(  # ruff: ignore[too-many-arguments, too-many-locals, too-many-positional-arguments] - extend rim constraints on the labelled mesh in section coordinates.
    mesh: meshers.Mesh,
    coords: np.ndarray,
    cut: np.ndarray,
    rz: np.ndarray,
    phases: np.ndarray,
    groups: list[list[tuple[int, gp_Pnt]]],
    indices: np.ndarray,
) -> np.ndarray:
    """Extend wall angles over the quotient of the swept Tet4 edge graph.

    Returns:
        Rotation angle at each corner and quadratic edge node.

    Raises:
        ValueError: Meridian corners do not correspond or a wall changes sector.
    """
    cells = mesh.tetrahedra
    corners = np.unique(cells[:, :4])
    section = coords[corners[cut[corners]]]
    distance, vertex = cKDTree(section).query(coords[corners])
    if distance.max() > MERIDIAN_MATCH_TOL_MM or len(np.unique(vertex)) != len(section):
        msg = "Ambiguous meridian corner correspondence"
        raise ValueError(msg)
    ids = np.full(len(coords), -1)
    ids[corners] = vertex
    matrix = _section_graph(ids, cells, len(section))
    values = np.full(len(section), np.nan)
    for tag in {tag for group in groups for tag, _ in group}:
        i, j = [i for i, group in enumerate(groups) if any(t == tag for t, _ in group)]
        if indices[i] != indices[j]:
            msg = f"Seam changes sector on face {tag}"
            raise ValueError(msg)
        wall = np.unique(ids[mesh.surface[mesh.boundary_tags == tag, :3]])
        delta = rz[j] - rz[i]
        t = np.clip((section[wall] - rz[i]) @ delta / (delta @ delta), 0, 1)
        values[wall] = phases[i] + t * (phases[j] - phases[i])
    free = np.isnan(values)
    if free.any():
        values[free] = spsolve(matrix[free][:, free], -matrix[free][:, ~free] @ values[~free])
    angle = np.empty(len(coords))
    angle[corners] = values[vertex]
    angle[cells[:, 4:]] = angle[cells[:, TET_EDGES]].mean(axis=2)
    return angle


def _check_cells(
    mesh: meshers.Mesh,
    points: np.ndarray,
    angle: np.ndarray,
    coords: np.ndarray,
    audit: dict,
) -> None:
    try:
        cell_geometry(points[mesh.tetrahedra])
    except RuntimeError:
        _, derivative = _shape(np.eye(4), TET_EDGES)
        for name, xyz in (("initial", mesh.points), ("rotated", points)):
            vertices = xyz[mesh.tetrahedra]
            jac = np.einsum("tni,qnj->tqij", vertices - vertices[:, :1], derivative)
            determinants = np.linalg.det(jac)
            audit[name + "_min_vertex_det_mm3"] = float(determinants.min())
            if name == "rotated":
                cell, vertex = np.unravel_index(determinants.argmin(), determinants.shape)
                nodes = mesh.tetrahedra[cell]
                audit["worst_vertex"] = {
                    "cell": int(cell),
                    "vertex": int(vertex),
                    "angle_rad": angle[nodes].tolist(),
                    "rz_mm": coords[nodes].tolist(),
                }
        raise


def _trim_errors(
    first: list[np.ndarray],
    last: list[np.ndarray],
    xyz: np.ndarray,
    tag: int,
) -> tuple[float, float, float]:
    worst = endpoint = bound = 0.0
    for a, b in zip(first, last, strict=True):
        direction = b - a
        t = np.clip((xyz - a) @ direction / (direction @ direction), 0, 1)
        worst = max(worst, np.linalg.norm(xyz - a - t[..., None] * direction, axis=2).max())
        endpoint = max(
            endpoint,
            *(np.linalg.norm(xyz[:, :2] - p, axis=2).min() for p in (a, b)),
        )
        # A quadratic edge lies in the convex hull of its Bezier controls.
        control = 2 * xyz[:, 2] - 0.5 * (xyz[:, 0] + xyz[:, 1])
        u = np.clip((control - a) @ direction / (direction @ direction), 0, 1)
        bound = max(
            bound,
            worst,
            np.linalg.norm(control - a - u[:, None] * direction, axis=1).max(),
        )
        intervals = np.sort(t[:, :2], axis=1)
        intervals = intervals[np.argsort(intervals[:, 0])]
        if np.any(intervals[1:, 0] > np.maximum.accumulate(intervals[:-1, 1]) + 1e-8):
            msg = f"Gap along original seam on face {tag}"
            raise ValueError(msg)
    return worst, endpoint, bound


def _audit_walls(  # ruff: ignore[too-many-arguments, too-many-locals] - compare rotated patch edges and solver sectors in the original CAD frame.
    mesh: meshers.Mesh,
    points: np.ndarray,
    constraints: dict[int, list[tuple[int, gp_Pnt]]],
    *,
    axes: tuple[np.ndarray, np.ndarray, np.ndarray],
    offset: np.ndarray,
    indices: np.ndarray,
    pitch: float,
    audit: dict,
) -> None:
    axis, radial, tangent = axes
    faces, tags = quadratic_exterior(points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    for tag in sorted({tag for ends in constraints.values() for tag, _ in ends}):
        sectors = {
            int(i)
            for i, group in zip(indices, constraints.values(), strict=True)
            if any(label == tag for label, _ in group)
        }
        if len(sectors) != 1:
            msg = f"Seam changes sector on face {tag}"
            raise ValueError(msg)
        sector = sectors.pop()
        theta = sector * pitch
        along = math.cos(theta) * radial + math.sin(theta) * tangent
        cut = (abs(offset @ np.cross(axis, along)) < CUT_TOL_MM) & (offset @ along > 0)
        ends = [
            [np.array(p.Coord()) for label, p in group if label == tag]
            for group in constraints.values()
        ]
        first, last = [group for group in ends if group]
        patch_faces = faces[tags == tag]
        edges = np.concatenate([patch_faces[:, [i, (i + 1) % 3, i + 3]] for i in range(3)])
        chain = edges[cut[edges].all(axis=1)]
        if len(chain) == 0:
            msg = f"Missing solver seam on face {tag}"
            raise ValueError(msg)
        worst, endpoint, bound = _trim_errors(first, last, points[chain], tag)
        audit["walls"][str(tag)] = {
            "sector": sector,
            "endpoint_mm": endpoint,
            "trace_nodes_mm": worst,
            "trace_bound_mm": bound,
        }
        _report(f"face {tag}, endpoint {endpoint:.6g} mm, Tri6 corners/midpoints {worst:.6g} mm")
        if max(endpoint, bound) > TRIM_TOL_MM:
            msg = f"Original trim missed on face {tag}"
            raise ValueError(msg)


def _rim_positions(
    constraints: dict[int, list[tuple[int, gp_Pnt]]],
    origin: np.ndarray,
    axes: tuple[np.ndarray, np.ndarray, np.ndarray],
    audit: dict,
) -> tuple[np.ndarray, np.ndarray]:
    axis, radial, tangent = axes
    rz, phases = [], []
    for endpoints in constraints.values():
        points = np.array([point.Coord() for _, point in endpoints])
        gap = np.linalg.norm(points - points[0], axis=1).max()
        audit.setdefault("rim_endpoint_spread_mm", []).append(float(gap))
        if gap > RIM_SPREAD_TOL_MM:
            msg = "Distinct trim endpoints require multiple phases on one rim"
            raise ValueError(msg)
        offset = points[0] - origin
        z = offset @ axis
        rz.append((np.linalg.norm(offset - z * axis), z))
        phases.append(math.atan2(offset @ tangent, offset @ radial))
    return np.asarray(rz), np.asarray(phases)


def prototype(  # ruff: ignore[too-many-locals] - keep the original and rotated coordinates for the determinant audit.
    path: Path,
    *,
    reindex: bool = False,
    radial_control: bool = False,
    audit: dict[str, object] | None = None,
    **kwargs: object,
) -> SimpleNamespace:
    """Return a mesh rotated to align each rim with its original CAD trim.

    Raises:
        ValueError: The original trim phases cannot be represented on one meridian cut.
    """
    frame, constraints = constraints_for(path)
    origin, axis, radial = map(
        np.array,
        (frame.Location().Coord(), frame.Direction().Coord(), frame.XDirection().Coord()),
    )
    tangent = np.cross(axis, radial)
    audit = {} if audit is None else audit
    audit["walls"] = {}
    rz, phases = _rim_positions(constraints, origin, (axis, radial, tangent), audit)
    if not reindex and np.ptp(phases) >= math.pi:
        msg = "Prototype requires phases in a common open semicircle"
        raise ValueError(msg)

    read = cad.read_revolution

    def one_cut(
        path: Path,
        size: float,
        max_tetrahedra: int,
        chord_tolerance: float | None,
    ) -> tuple[_Meridian, tuple[float, float, float] | None]:
        section, torus = read(path, size, max_tetrahedra, chord_tolerance)
        return (*section[:-1], [0.0]), torus

    with patch.object(cad, "read_revolution", one_cut):
        mesh = generate(path, **kwargs)
    offset = mesh.points - origin
    z = offset @ axis
    spoke = offset - z[:, None] * axis
    coords = np.column_stack((np.linalg.norm(spoke, axis=1), z))
    pitch = math.tau
    indices = np.zeros(len(phases), dtype=int)
    if reindex:
        corners = np.unique(mesh.tetrahedra[:, :4])
        theta = np.arctan2(spoke[corners] @ tangent, spoke[corners] @ radial)
        pitch = theta[theta > POSITIVE_ANGLE_TOL_RAD].min()
        count = round(math.tau / pitch)
        pitch = math.tau / count
        if np.max(abs(theta / pitch - np.rint(theta / pitch))) > SECTOR_INDEX_TOL:
            msg = "Nonuniform corner sectors"
            raise ValueError(msg)
        indices = np.floor(np.asarray(phases) / pitch + 0.5).astype(int)
        phases -= indices * pitch
        indices %= count
        audit.update(sectors=count, rim_residual_rad=phases.tolist())
        _report("sector count", count, "rim sectors", indices, "residuals", phases)
    cut = (abs(offset @ tangent) < CUT_TOL_MM) & (offset @ radial > 0)
    angle = section_angles(
        mesh,
        coords,
        cut,
        np.asarray(rz),
        phases,
        list(constraints.values()),
        indices,
    )
    if radial_control:
        # Diagnostic for the two constant-radius walls of a straight tube.
        radii = np.array(rz)[:, 0]
        order = np.argsort(radii)
        angle = np.interp(coords[:, 0], radii[order], np.asarray(phases)[order])
    points = origin + z[:, None] * axis + np.cos(angle[:, None]) * spoke
    points += np.sin(angle[:, None]) * np.cross(axis, spoke)
    _audit_walls(
        mesh,
        points,
        constraints,
        axes=(axis, radial, tangent),
        offset=offset,
        indices=indices,
        pitch=pitch,
        audit=audit,
    )
    _check_cells(mesh, points, angle, coords, audit)
    return SimpleNamespace(
        points=points,
        tetrahedra=mesh.tetrahedra,
        surface=mesh.surface,
        boundary_tags=mesh.boundary_tags,
    )


if __name__ == "__main__":
    from cad_sleeve_transfer import case
    from test_cad_revolution import _offset_bore, _write  # ruff: ignore[import-private-name] - use the regression fixture and its STEP writer.

    path = Path("benchmarks/cad/corpus/oblique-transfer.iges")
    inspect(path)
    for route, size in (("revolution", 0.9375), ("gmsh", 1.125), ("gmsh-sewn", 1.125)):
        _report(route, case(path, route, size, None))
    with patch.object(meshers, "generate_cad", prototype):
        _report("prototype", case(path, "revolution", 0.9375, None))
    for budget in (1863, 1862):
        try:
            result = prototype(
                path,
                method="revolution",
                size=0.9375,
                order=2,
                max_tetrahedra=budget,
            )
            _report("budget", budget, "returned", len(result.tetrahedra))
        except (ValueError, RuntimeError) as exc:
            _report("budget", budget, exc)
    with TemporaryDirectory() as directory:
        for angle in (1.21e-9, 0.717):
            tube = Path(directory) / "tube.step"
            _write(_offset_bore(0, angle)[0], tube)
            try:
                result = prototype(tube, method="revolution", size=0.75, order=2)
                _report("tube", angle, "valid cells", len(result.tetrahedra))
            except (ValueError, RuntimeError) as exc:
                _report("tube", angle, exc)
