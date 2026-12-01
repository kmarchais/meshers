"""Sample both sides of finite revolved faces on solver-read quadratic grids."""

import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

import meshers
from meshers import _cad_revolution as cad_reader
from meshers._cad_import import _read_shape
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.TopAbs import TopAbs_FACE
import numpy as np
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job
from scipy.spatial import cKDTree

import cad_sleeve_quadratic as sleeve
import cad_sleeve_transfer as transfer
import cad_tube_quadratic as quad
from cad_hex8 import _read_grid
from cad_sleeve_sector import prototype, tube
from test_cad_revolution import _offset_bore, _write, ocp, primitives
from tools.cad_benchmark import _configuration, _digest
from tools.performance_worker import cell_geometry

CORPUS = Path("benchmarks/cad/corpus")


def lattice(n):
    return np.array([(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]) / n


def segment_distance(xyz, a, b):
    rz = np.stack((np.linalg.norm(xyz[..., :2], axis=-1), xyz[..., 2]), axis=-1)
    delta = b - a
    t = np.clip((rz - a) @ delta / (delta @ delta), 0, 1)
    return np.linalg.norm(rz - a - t[..., None] * delta, axis=-1)


def reverse(cad, triangles, tree, centers, radii):
    # The quadratic Bezier control hull lies inside this bounding sphere.
    # A vertex on the nearest-center face supplies an initial upper bound.
    _, ids = tree.query(cad)
    upper = np.linalg.norm(cad - triangles[ids, 0], axis=1)
    groups = tree.query_ball_point(cad, upper + radii.max())
    source = np.repeat(np.arange(len(cad)), [len(group) for group in groups])
    ids = np.concatenate(groups).astype(int)
    keep = np.linalg.norm(cad[source] - centers[ids], axis=1) <= upper[source] + radii[ids] + 1e-12
    source, ids = source[keep], ids[keep]
    patches, targets = triangles[ids], cad[source]
    b = np.full((len(ids), 3), 1 / 3)
    for _ in range(5):
        shape, grad = quad._shape(b, quad.TRI_EDGES)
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
    best = np.linalg.norm(
        targets - np.einsum("ni,nij->nj", quad._shape(b, quad.TRI_EDGES)[0], patches), axis=1
    )
    for k, (i, j) in enumerate(quad.TRI_EDGES):
        a, end, mid = patches[:, i], patches[:, j], patches[:, k + 3]
        curvature = 2 * (end + a - 2 * mid)
        linear = end - a - curvature
        t = np.full((len(ids), 1), 0.5)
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
            best, np.linalg.norm(targets - (a + t * (linear + t * curvature)), axis=1)
        )
    np.minimum.at(upper, source, best)
    return upper.max()


def trimmed_profile(face):
    surface = BRepAdaptor_Surface(face)
    kind = surface.GetType().name
    u0, u1 = surface.FirstUParameter(), surface.LastUParameter()
    v0, v1 = surface.FirstVParameter(), surface.LastVParameter()
    if kind == "GeomAbs_Plane":
        rims = [
            BRepAdaptor_Curve(cad_reader.TopoDS.Edge_s(edge)).Circle()
            for edge in cad_reader.index_shapes(face, cad_reader.TopAbs_EDGE)
        ]
        first, second = rims
        axis = first.Axis()
        origin = np.array(axis.Location().Coord())
        radial = np.array(first.Position().XDirection().Coord())
        ends = np.array([(first.Radius(), 0), (second.Radius(), 0)])
        if first.Location().Distance(second.Location()) > 1e-7:
            raise ValueError("Nonconcentric annular trims")
    else:
        axis = {
            "GeomAbs_Cylinder": lambda: surface.Cylinder().Axis(),
            "GeomAbs_Cone": lambda: surface.Cone().Axis(),
            "GeomAbs_SurfaceOfRevolution": surface.AxeOfRevolution,
        }[kind]()
        origin = np.array(axis.Location().Coord())
        direction = np.array(axis.Direction().Coord())
        if abs(u1 - u0 - math.tau) > 1e-7:
            raise ValueError("Incomplete revolved face")
        endpoints = np.array([surface.Value(u0, v).Coord() for v in (v0, v1)]) - origin
        heights = endpoints @ direction
        spokes = endpoints - heights[:, None] * direction
        radial = spokes[0] / np.linalg.norm(spokes[0])
        ends = np.column_stack((np.linalg.norm(spokes, axis=1), heights))
    direction = np.array(axis.Direction().Coord())
    frame = np.array([radial, np.cross(direction, radial), direction]).T
    return origin, frame, ends


def audit(world, xyz, faces, tags, profile, scale, path):
    raw = cad_reader.index_shapes(_read_shape(path), TopAbs_FACE)
    segments = list(zip(profile, np.roll(profile, -1, axis=0), strict=True))
    mapped, rows = {}, {}
    for tag in np.unique(tags):
        triangles = xyz[faces[tags == tag]]
        segment = int(np.argmin([segment_distance(triangles, a, b).max() for a, b in segments]))
        if segment in mapped:
            raise ValueError("Duplicate physical patch")
        mapped[segment] = int(tag)
        face = cad_reader.TopoDS.Face_s(raw.FindKey(int(tag)))
        origin, frame, (a, b) = trimmed_profile(face)
        rims = [
            BRepAdaptor_Curve(cad_reader.TopoDS.Edge_s(edge))
            for edge in cad_reader.index_shapes(face, cad_reader.TopAbs_EDGE)
        ]
        spline_trim = any(r.GetType().name == "GeomAbs_BSplineCurve" for r in rims)
        edge_cache = {}
        triangles = (world[faces[tags == tag]] - origin) @ frame
        exact_checks = []
        i, j = quad.TRI_EDGES.T
        controls = np.concatenate(
            (triangles[:, :3], 2 * triangles[:, 3:] - (triangles[:, i] + triangles[:, j]) / 2),
            axis=1,
        )
        centers = controls.mean(axis=1)
        radii = np.linalg.norm(controls - centers[:, None], axis=-1).max(axis=1)
        tree = cKDTree(centers)
        levels = []
        for n in (4, 8, 16, 32, 64):
            basis = quad._shape(lattice(n), quad.TRI_EDGES)[0]
            forward = -1
            for group in np.array_split(triangles, 1 + len(triangles) // 64):
                samples = basis @ group
                distances = segment_distance(samples, a, b)
                if spline_trim:
                    # Use the trimmed OCC face in the end bands of the IGES
                    # walls whose 3D boundary curves are rational splines.
                    rz = np.stack(
                        (np.linalg.norm(samples[..., :2], axis=-1), samples[..., 2]), axis=-1
                    )
                    along = ((rz - a) @ (b - a)) / np.linalg.norm(b - a)
                    near = (along < 0.002 * scale) | (along > np.linalg.norm(b - a) - 0.002 * scale)
                    for k, l in zip(*np.nonzero(near), strict=True):
                        point = samples[k, l] @ frame.T + origin
                        key = tuple(point.round(12))
                        if key not in edge_cache:
                            vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
                            query = BRepExtrema_DistShapeShape(vertex, face)
                            if not query.IsDone():
                                raise RuntimeError("Trimmed wall distance failed")
                            edge_cache[key] = query.Value()
                        distances[k, l] = edge_cache[key]
                index = np.unravel_index(distances.argmax(), distances.shape)
                if distances[index] > forward:
                    forward = distances[index]
                    worst = samples[index] @ frame.T + origin
            vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*worst)).Vertex()
            exact = BRepExtrema_DistShapeShape(vertex, face)
            if not exact.IsDone():
                raise RuntimeError("Trimmed face distance failed")
            exact_checks.append(exact.Value())
            angles = np.arange(8 * n) * math.tau / (8 * n)
            rz = a + np.linspace(0, 1, n + 1)[:, None] * (b - a)
            cad = np.stack(
                np.broadcast_arrays(
                    rz[:, 0, None] * np.cos(angles), rz[:, 0, None] * np.sin(angles), rz[:, 1, None]
                ),
                axis=-1,
            ).reshape(-1, 3)
            raw_edges = np.array([
                rim.Value(t).Coord()
                for rim in rims
                for t in np.linspace(rim.FirstParameter(), rim.LastParameter(), 8 * n + 1)
            ])
            cad = np.vstack((cad, (raw_edges - origin) @ frame))
            backward = max(
                reverse(chunk, triangles, tree, centers, radii)
                for chunk in np.array_split(cad, 1 + len(cad) // 512)
            )
            levels.append(dict(n=n, cad_samples=len(cad), forward_mm=forward, reverse_mm=backward))
            if len(levels) >= 3:
                values = np.array([[v["forward_mm"], v["reverse_mm"]] for v in levels[-3:]])
                if np.abs(np.diff(values, axis=0)).max() <= 0.0001 * scale:
                    break
        rows[int(tag)] = dict(
            segment=segment,
            occ_forward_witness_mm=exact_checks,
            levels=levels,
            converged=bool(np.abs(np.diff(values, axis=0)).max() <= 0.0001 * scale),
            within_tolerance=bool(max(forward, backward) <= 0.002 * scale),
        )
    if len(mapped) != len(profile):
        raise ValueError("Missing physical patch")
    return rows, mapped


def run(folder, ext, angle, inner, scale, route, row):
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
        _write(ocp.BRepAlgoAPI.BRepAlgoAPI_Cut(outer, bore).Shape(), path)
        profile = np.array([(inner, 0), (4, 0), (4, 3), (inner, 3)]) * scale
        size = 0.75 * scale
    row.update(input_sha256=_digest(path), size_mm=size, distance_limit_mm=0.002 * scale)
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
    else:
        mesh = (
            prototype(path, reindex=True, audit={}, method="revolution", order=2, size=size)
            if route == "sector"
            else meshers.generate_cad(path, method="revolution", order=2, size=size)
        )
        arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    row["generation_s"] = perf_counter() - start
    start = perf_counter()
    mesh = meshers.Mesh(*arrays, tuple(np.empty((0, 2), int) for _ in range(3)), {})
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
    faces, tags = quad.quadratic_exterior(xyz, cells, connectivity, data)
    row.update(
        volume_mm3=cell_geometry(xyz[cells]).sum(),
        cells=len(cells),
        io_validity_s=perf_counter() - start,
    )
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
        raise ValueError("Physical patch labels differ from archived CAD order")
    row["face_audit_s"] = perf_counter() - start
    if stepped:
        result = transfer.pressure(xyz, cells, faces, tags, mapped)
        ref = json.loads((CORPUS / "2026-12-01-sleeve-transfer.json").read_text())["reference"]
        target, allowance = ref["compliance"][-1], ref["allowance"]
        error = (abs(result["compliance"] - target) + allowance) / (target - allowance)
        row.update(
            pressure_error=error,
            residual=result["residual"],
            pressure_pass=bool(error <= 0.01 and result["residual"] <= 1e-8),
        )
    else:
        with patch.multiple(
            tube,
            INNER=inner * scale,
            OUTER=4 * scale,
            HEIGHT=3 * scale,
            RESIDUAL_ATOL=tube.RESIDUAL_ATOL * scale**2,
            CG_ATOL=tube.CG_ATOL * scale**2,
        ):
            result = quad.solve_tube(xyz, cells, faces, tags)
        row.update(
            pressure_error=result["relative_error"],
            residual_n=result["absolute_residual_n"],
            pressure_pass=result["accepted"],
        )


def main():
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
    trials = [
        (case, route)
        for case in cases
        for route in (
            ["native", "sector", "gmsh", "gmsh-sewn"]
            if case[0] == "iges"
            else ["native", "sector", "gmsh"]
        )
    ]
    report = dict(configuration=_configuration(), runs=[])
    config = report["configuration"]
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config.pop("gmsh_sweep")
    config.pop("gmsh_algorithm_3d")
    config["gmsh_options"].update({"Mesh.ElementOrder": 2, "Mesh.Algorithm3D": 1})
    config["script_sha256"][str(Path(__file__).relative_to(Path.cwd()))] = _digest(Path(__file__))
    with TemporaryDirectory() as tmp, Job(parts=["audit"]) as job, job.part("audit") as part:
        for i, ((ext, angle, inner, scale), route) in enumerate(trials):
            row = dict(ext=ext, angle=angle, inner=inner, scale=scale, route=route)
            part.update(
                i / len(trials), f"{route} {ext} face audit", case=i + 1, scale=scale, force=True
            )
            try:
                run(Path(tmp), ext, angle, inner, scale, route, row)
            except Exception as exc:
                row["failure"] = str(exc)
            report["runs"].append(row)
            (CORPUS / "2026-12-01-sleeve-faces.json").write_text(
                json.dumps(report, indent=2) + "\n"
            )
        part.update(1, "Finished face audits", cases=len(trials), force=True)


if __name__ == "__main__":
    main()
