"""Experimental per-rim rotation and solver-side checks for straight sleeve generators."""

from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import math
from types import SimpleNamespace
from unittest.mock import patch

from cad_tube_quadratic import quadratic_exterior
from tools.performance_worker import cell_geometry

import meshers
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import spsolve
from cad_tube_quadratic import TET_EDGES

from meshers import _cad_revolution as cad
from meshers._cad_import import _read_shape
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.TopAbs import TopAbs_FACE


def constraints_for(path):
    original = _read_shape(path)
    solid, faces = cad.read_solid(path)
    edges = cad.index_shapes(solid, cad.TopAbs_EDGE)
    raw_faces = cad.index_shapes(original, TopAbs_FACE)
    frame, _, sectors = cad._generators(faces, edges)
    constraints = {}
    print(path.name, "global seam angles", sectors)
    for tag, face in enumerate(faces, 1):
        if cad._axis(cad.BRepAdaptor_Surface(face)) is None:
            continue
        curve, rims = cad._revolved_face(face, edges)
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


def inspect(path):
    frame, constraints = constraints_for(path)
    for rim, endpoints in constraints.items():
        for (i, p), (j, q) in combinations(endpoints, 2):
            spoke = cad._spoke(frame, p)
            angle = spoke.Angle(cad._spoke(frame, q))
            print(f"rim {rim}, faces {i}/{j}, gap {p.Distance(q):.12g} mm, phase {angle:.12g} rad")


generate = meshers.generate_cad


def section_angles(mesh, coords, cut, rz, phases, groups, indices):
    """Extend wall angles over the quotient of the swept Tet4 edge graph."""
    cells = mesh.tetrahedra
    corners = np.unique(cells[:, :4])
    section = coords[corners[cut[corners]]]
    distance, vertex = cKDTree(section).query(coords[corners])
    if distance.max() > 1e-8 or len(np.unique(vertex)) != len(section):
        raise ValueError("Ambiguous meridian corner correspondence")
    ids = np.full(len(coords), -1)
    ids[corners] = vertex
    edges = ids[cells[:, TET_EDGES]].reshape(-1, 2)
    a, b = np.unique(np.sort(edges, axis=1), axis=0).T
    keep = a != b
    a, b = a[keep], b[keep]
    graph = coo_matrix((np.ones(len(a)), (a, b)), shape=(len(section), len(section)))
    matrix = laplacian(graph + graph.T).tocsr()
    values = np.full(len(section), np.nan)
    for tag in {tag for group in groups for tag, _ in group}:
        i, j = [i for i, group in enumerate(groups) if any(t == tag for t, _ in group)]
        if indices[i] != indices[j]:
            raise ValueError(f"Seam changes sector on face {tag}")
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


def prototype(path, *, reindex=False, radial_control=False, audit=None, **kwargs):
    frame, constraints = constraints_for(path)
    origin, axis, radial = map(
        np.array, (frame.Location().Coord(), frame.Direction().Coord(), frame.XDirection().Coord())
    )
    tangent = np.cross(axis, radial)
    audit = {} if audit is None else audit
    audit["walls"] = {}
    rz, phases = [], []
    for endpoints in constraints.values():
        points = np.array([point.Coord() for _, point in endpoints])
        gap = np.linalg.norm(points - points[0], axis=1).max()
        audit.setdefault("rim_endpoint_spread_mm", []).append(float(gap))
        if gap > 1e-10:
            raise ValueError("Distinct trim endpoints require multiple phases on one rim")
        offset = points[0] - origin
        z = offset @ axis
        rz.append((np.linalg.norm(offset - z * axis), z))
        phases.append(math.atan2(offset @ tangent, offset @ radial))
    if not reindex and np.ptp(phases) >= math.pi:
        raise ValueError("Prototype requires phases in a common open semicircle")

    read = cad.read_revolution

    def one_cut(*args):
        section, torus = read(*args)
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
        pitch = theta[theta > 1e-8].min()
        count = round(math.tau / pitch)
        pitch = math.tau / count
        if np.max(abs(theta / pitch - np.rint(theta / pitch))) > 1e-7:
            raise ValueError("Nonuniform corner sectors")
        indices = np.floor(np.asarray(phases) / pitch + 0.5).astype(int)
        phases = phases - indices * pitch
        indices %= count
        audit.update(sectors=count, rim_residual_rad=phases.tolist())
        print("sector count", count, "rim sectors", indices, "residuals", phases)
    cut = (abs(offset @ tangent) < 1e-9) & (offset @ radial > 0)
    angle = section_angles(
        mesh, coords, cut, np.asarray(rz), phases, list(constraints.values()), indices
    )
    if radial_control:
        # Diagnostic for the two constant-radius walls of a straight tube.
        radii = np.array(rz)[:, 0]
        order = np.argsort(radii)
        angle = np.interp(coords[:, 0], radii[order], np.asarray(phases)[order])
    points = origin + z[:, None] * axis + np.cos(angle[:, None]) * spoke
    points += np.sin(angle[:, None]) * np.cross(axis, spoke)
    faces, tags = quadratic_exterior(points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    for tag in sorted({tag for ends in constraints.values() for tag, _ in ends}):
        sectors = {
            int(i)
            for i, group in zip(indices, constraints.values(), strict=True)
            if any(label == tag for label, _ in group)
        }
        if len(sectors) != 1:
            raise ValueError(f"Seam changes sector on face {tag}")
        sector = sectors.pop()
        theta = sector * pitch
        along = math.cos(theta) * radial + math.sin(theta) * tangent
        cut = (abs(offset @ np.cross(axis, along)) < 1e-9) & (offset @ along > 0)
        ends = [
            [np.array(p.Coord()) for label, p in group if label == tag]
            for group in constraints.values()
        ]
        first, last = [group for group in ends if group]
        patch_faces = faces[tags == tag]
        chain = []
        for i in range(3):
            edges = patch_faces[:, [i, (i + 1) % 3, i + 3]]
            chain.extend(edges[cut[edges].all(axis=1)])
        chain = np.array(chain)
        if len(chain) == 0:
            raise ValueError(f"Missing solver seam on face {tag}")
        worst = endpoint = bound = 0.0
        for a, b in zip(first, last, strict=True):
            direction = b - a
            xyz = points[chain]
            t = np.clip((xyz - a) @ direction / (direction @ direction), 0, 1)
            worst = max(worst, np.linalg.norm(xyz - a - t[..., None] * direction, axis=2).max())
            endpoint = max(
                endpoint, *(np.linalg.norm(xyz[:, :2] - p, axis=2).min() for p in (a, b))
            )
            # A quadratic edge lies in the convex hull of its Bezier controls.
            control = 2 * xyz[:, 2] - 0.5 * (xyz[:, 0] + xyz[:, 1])
            u = np.clip((control - a) @ direction / (direction @ direction), 0, 1)
            bound = max(
                bound, worst, np.linalg.norm(control - a - u[:, None] * direction, axis=1).max()
            )
            intervals = np.sort(t[:, :2], axis=1)
            intervals = intervals[np.argsort(intervals[:, 0])]
            if np.any(intervals[1:, 0] > np.maximum.accumulate(intervals[:-1, 1]) + 1e-8):
                raise ValueError(f"Gap along original seam on face {tag}")
        audit["walls"][str(tag)] = dict(
            sector=sector, endpoint_mm=endpoint, trace_nodes_mm=worst, trace_bound_mm=bound
        )
        print(f"face {tag}, endpoint {endpoint:.6g} mm, Tri6 corners/midpoints {worst:.6g} mm")
        if max(endpoint, bound) > 5e-8:
            raise ValueError(f"Original trim missed on face {tag}")
    try:
        cell_geometry(points[mesh.tetrahedra])
    except RuntimeError:
        from cad_tube_quadratic import _shape, TET_EDGES

        _, derivative = _shape(np.eye(4), TET_EDGES)
        for name, xyz in (("initial", mesh.points), ("rotated", points)):
            vertices = xyz[mesh.tetrahedra]
            jac = np.einsum("tni,qnj->tqij", vertices - vertices[:, :1], derivative)
            determinants = np.linalg.det(jac)
            audit[name + "_min_vertex_det_mm3"] = float(determinants.min())
            if name == "rotated":
                cell, vertex = np.unravel_index(determinants.argmin(), determinants.shape)
                nodes = mesh.tetrahedra[cell]
                audit["worst_vertex"] = dict(
                    cell=int(cell),
                    vertex=int(vertex),
                    angle_rad=angle[nodes].tolist(),
                    rz_mm=coords[nodes].tolist(),
                )
        raise
    return SimpleNamespace(
        points=points,
        tetrahedra=mesh.tetrahedra,
        surface=mesh.surface,
        boundary_tags=mesh.boundary_tags,
    )


if __name__ == "__main__":
    from cad_sleeve_transfer import case
    from test_cad_revolution import _offset_bore, _write

    path = Path("benchmarks/cad/corpus/oblique-transfer.iges")
    inspect(path)
    for route, size in (("revolution", 0.9375), ("gmsh", 1.125), ("gmsh-sewn", 1.125)):
        print(route, case(path, route, size, None))
    with patch.object(meshers, "generate_cad", prototype):
        print("prototype", case(path, "revolution", 0.9375, None))
    for budget in (1863, 1862):
        try:
            result = prototype(
                path, method="revolution", size=0.9375, order=2, max_tetrahedra=budget
            )
            print("budget", budget, "returned", len(result.tetrahedra))
        except (ValueError, RuntimeError) as exc:
            print("budget", budget, exc)
    with TemporaryDirectory() as directory:
        for angle in (1.21e-9, 0.717):
            tube = Path(directory) / "tube.step"
            _write(_offset_bore(0, angle)[0], tube)
            try:
                result = prototype(tube, method="revolution", size=0.75, order=2)
                print("tube", angle, "valid cells", len(result.tetrahedra))
            except (ValueError, RuntimeError) as exc:
                print("tube", angle, exc)
