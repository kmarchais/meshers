# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Measure linear tetrahedra against the analytic solids in fixtures, in millimetres."""

from itertools import combinations

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from vtkmodules.vtkCommonCore import reference, vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData, vtkStaticCellLocator

# Indexed in the Open CASCADE face traversal order of the pinned exchange files.
FACES = {
    "box": ("x-", "x+", "y-", "y+", "z-", "z+"),
    "tube": ("outer", "z+", "z-", "bore"),
    "plate": ("x-", "y-", "z+", "y+", "z-", "x+", "bore"),
}
AREA = {"box": 96.0, "tube": np.pi * (25 - 9), "plate": 96.0 - np.pi * 1.5**2}
AXES = np.array([12.0, 8.0, 4.0])
MANIFOLD_INCIDENCE = 2
TET_FACES = np.array([(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)])
EDGES = tuple(combinations(range(4), 2))


def _grid(a: NDArray, b: NDArray) -> tuple[NDArray, NDArray]:
    x, y = np.meshgrid(a, b)
    return x.ravel(), y.ravel()


def _polar(radius: NDArray, angle: NDArray, z: NDArray, case: str) -> NDArray:
    x, y = (4, 3) if case == "plate" else (0, 0)
    return np.column_stack((x + radius * np.cos(angle), y + radius * np.sin(angle), z))


def _probes(case: str, face: str) -> NDArray:
    """Return analytic face samples, including rims and edges."""
    unit = np.linspace(0, 1, 17)
    angles = np.arange(128) * (2 * np.pi / 128)
    bore = 1.5 if case == "plate" else 3.0
    if face in {"outer", "bore"}:
        angle, z = _grid(angles, 4 * unit)
        return _polar(np.full_like(z, 5 if face == "outer" else bore), angle, z, case)
    axis = "xyz".index(face[0])
    fixed = AXES[axis] if face[1] == "+" else 0
    if case == "tube":
        angle, radius = _grid(angles, 3 + 2 * unit)
        return _polar(radius, angle, np.full_like(radius, fixed), case)
    a, b = [i for i in range(3) if i != axis]
    u, v = _grid(AXES[a] * unit, AXES[b] * unit)
    points = np.full((len(u), 3), fixed, dtype=float)
    points[:, a], points[:, b] = u, v
    if case == "plate" and face[0] == "z":
        keep = np.hypot(u - 4, v - 3) >= bore
        rim = _polar(np.full_like(angles, bore), angles, np.full_like(angles, fixed), case)
        points = np.vstack((points[keep], rim))
    return points


def _distance(case: str, face: str, p: NDArray) -> NDArray:
    """Return Euclidean distance to one trimmed analytic face, including its boundary."""
    x, y, z = p.T
    radius = np.hypot(x - 4, y - 3) if case == "plate" else np.hypot(x, y)
    bore = 1.5 if case == "plate" else 3.0
    if face in {"outer", "bore"}:
        return np.hypot(radius - (5 if face == "outer" else bore), z - np.clip(z, 0, 4))
    axis = "xyz".index(face[0])
    normal = p[:, axis] - (AXES[axis] if face[1] == "+" else 0)
    if case == "tube":
        return np.hypot(normal, radius - np.clip(radius, 3, 5))
    excess = p - np.clip(p, 0, AXES)
    excess[:, axis] = normal
    distance = np.linalg.norm(excess, axis=1)
    if case == "plate" and face[0] == "z":
        distance = np.maximum(distance, np.hypot(normal, np.maximum(bore - radius, 0)))
    return distance


def _reverse_distance(points: NDArray, surface: NDArray, probes: NDArray) -> float:
    vertices = vtkPoints()
    vertices.SetData(numpy_to_vtk(points, deep=True))
    cells = vtkCellArray()
    cells.SetData(3, numpy_to_vtkIdTypeArray(surface.ravel(), deep=True))
    poly = vtkPolyData()
    poly.SetPoints(vertices)
    poly.SetPolys(cells)
    locator = vtkStaticCellLocator()
    locator.SetDataSet(poly)
    locator.BuildLocator()
    cell, subcell, squared = reference(0), reference(0), reference(0.0)
    closest = [0.0, 0.0, 0.0]
    maximum = 0.0
    for p in probes:
        locator.FindClosestPoint(p, closest, cell, subcell, squared)
        maximum = max(maximum, float(squared))
    return maximum**0.5


def _face_metrics(case: str, points: NDArray, surface: NDArray, tags: NDArray) -> dict:
    by_face = {}
    facets = points[surface]
    # All vertices can be on a rim. Compare whole facets, allowing ties at numerical precision.
    errors = np.array([
        _distance(case, face, facets.reshape(-1, 3)).reshape(-1, 3).max(axis=1)
        for face in FACES[case]
    ])
    nearest = errors.min(axis=0)
    wrong = int(np.count_nonzero(~np.isin(tags, np.arange(1, len(errors) + 1))))
    for tag, face in enumerate(FACES[case], 1):
        keep = tags == tag
        tri = facets[keep]
        wrong += int(np.count_nonzero(errors[tag - 1, keep] > nearest[keep] + 1e-8))
        row = {"tag": tag, "triangles": len(tri)}
        by_face[face] = row
        if not len(tri):
            continue
        a, b, c = tri.transpose(1, 0, 2)
        probes = _probes(case, face)
        samples = np.vstack((a, b, c, (a + b) / 2, (b + c) / 2, (a + c) / 2, tri.mean(axis=1)))
        row.update(
            area_mm2=float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2),
            mesh_to_cad_max_mm=float(_distance(case, face, samples).max()),
            cad_to_mesh_max_mm=_reverse_distance(points, surface[keep], probes),
            cad_probes=len(probes),
        )
    complete = all(face["triangles"] for face in by_face.values())
    return {
        "faces": by_face,
        "mislabelled_triangles": wrong,
        "all_faces_present": complete,
        "two_sided_max_mm": max(
            max(face["mesh_to_cad_max_mm"], face["cad_to_mesh_max_mm"]) for face in by_face.values()
        )
        if complete
        else None,
    }


def _orientation(triangles: NDArray) -> NDArray:
    a, b, c = triangles.T
    return np.where((a > b) ^ (a > c) ^ (b > c), -1, 1)


def _topology(tets: NDArray, surface: NDArray, volumes: NDArray) -> dict:  # ruff: ignore[too-many-locals] - shared face incidence arrays.
    faces = tets[:, TET_FACES].reshape(-1, 3)
    canonical, first, inverse, counts = np.unique(
        np.sort(faces, axis=1),
        return_index=True,
        return_inverse=True,
        return_counts=True,
        axis=0,
    )
    orientation = np.bincount(inverse, weights=_orientation(faces))
    order = np.argsort(inverse, kind="stable")
    start = np.cumsum(counts) - counts
    internal = start[counts == MANIFOLD_INCIDENCE]
    graph = coo_array(
        (np.ones(len(internal)), (order[internal] // 4, order[internal + 1] // 4)),
        shape=(len(tets), len(tets)),
    )
    _, components = connected_components(graph, directed=False)
    skin, skin_index = np.unique(np.sort(surface, axis=1), return_index=True, axis=0)
    exterior = np.array_equal(skin, canonical[counts == 1]) and len(skin) == len(surface)
    flipped = (
        int(
            np.count_nonzero(
                _orientation(surface[skin_index]) != _orientation(faces[first[counts == 1]]),
            ),
        )
        if exterior
        else None
    )
    edges, incidence = np.unique(
        np.sort(surface[:, [(0, 1), (1, 2), (2, 0)]].reshape(-1, 2), axis=1),
        return_counts=True,
        axis=0,
    )
    return {
        "component_signed_volumes_mm3": np.bincount(components, weights=volumes).tolist(),
        "surface_matches_tetrahedral_boundary": exterior,
        "boundary_winding_mismatches": flipped,
        "nonmanifold_tet_faces": int((counts > MANIFOLD_INCIDENCE).sum()),
        "inconsistent_interior_orientations": int(
            ((counts == MANIFOLD_INCIDENCE) & (orientation != 0)).sum(),
        ),
        "boundary_edges_with_incidence_other_than_two": int(
            (incidence != MANIFOLD_INCIDENCE).sum(),
        ),
        "boundary_euler_characteristic": len(np.unique(surface)) - len(edges) + len(surface),
    }


def triangle_quality(points: NDArray) -> NDArray:
    """Return normalized MMG shape scores for triangles in three dimensions."""
    edges = np.roll(points, -1, axis=-2) - points
    twice_area = np.linalg.norm(np.cross(edges[..., 0, :], edges[..., 1, :]), axis=-1)
    return 2 * np.sqrt(3) * twice_area / np.sum(edges**2, axis=(-2, -1))


def _percentiles(values: NDArray) -> dict:
    percentiles = (0, 5, 50, 95, 100)
    return dict(
        zip(
            ("min", "p05", "median", "p95", "max"),
            np.percentile(values, percentiles).tolist(),
            strict=True,
        ),
    )


def measure(case: str, points: NDArray, tets: NDArray, surface: NDArray, tags: NDArray) -> dict:
    """Audit the returned arrays without using either mesher's diagnostics.

    Returns:
        Topology, shape, geometry and label measurements.

    Raises:
        ValueError: The mesh arrays do not encode finite Tri3 and Tet4 geometry.
    """
    for indices, width in ((surface, 3), (tets, 4)):
        if (
            indices.shape[1:] != (width,)
            or not len(indices)
            or not np.issubdtype(indices.dtype, np.integer)
            or indices.min() < 0
            or indices.max() >= len(points)
        ):
            msg = "Invalid Tri3 or Tet4 connectivity"
            raise ValueError(msg)
    if points.shape[1:] != (3,) or not np.isfinite(points).all():
        msg = "Expected finite 3D coordinates"
        raise ValueError(msg)
    if tags.shape != (len(surface),) or not np.issubdtype(tags.dtype, np.integer):
        msg = "Expected one integer face tag per boundary triangle"
        raise ValueError(msg)
    p = points[tets]
    signed = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    edges2 = sum(np.sum((p[:, a] - p[:, b]) ** 2, axis=1) for a, b in EDGES)
    quality = np.divide(72 * np.sqrt(3) * signed, np.maximum(edges2, 1e-200) ** 1.5)
    faces = p[:, TET_FACES]
    normals = np.cross(faces[:, :, 1] - faces[:, :, 0], faces[:, :, 2] - faces[:, :, 0])
    normals /= np.maximum(np.linalg.norm(normals, axis=2, keepdims=True), 1e-300)
    angles = np.array([
        np.degrees(np.arccos(np.clip(-np.sum(normals[:, i] * normals[:, j], axis=1), -1, 1)))
        for i, j in EDGES
    ])
    exact = AREA[case] * 4
    geometry = _face_metrics(case, points, surface, tags)
    topology = _topology(tets, surface, signed)
    orphan = len(points) - len(np.unique(tets))
    coincident = len(points) - len(np.unique(points, axis=0))
    valid = (
        orphan == coincident == 0
        and signed.min() > 0
        and topology["surface_matches_tetrahedral_boundary"]
        and topology["boundary_winding_mismatches"] == 0
        and topology["nonmanifold_tet_faces"] == 0
        and topology["inconsistent_interior_orientations"] == 0
        and topology["boundary_edges_with_incidence_other_than_two"] == 0
        and topology["boundary_euler_characteristic"] == (2 if case == "box" else 0)
        and len(topology["component_signed_volumes_mm3"]) == 1
        and geometry["mislabelled_triangles"] == 0
        and geometry["all_faces_present"]
    )
    return {
        "nodes": len(points),
        "tetrahedra": len(tets),
        "boundary_triangles": len(surface),
        "orphan_nodes": orphan,
        "coincident_nodes": coincident,
        "nonpositive_tetrahedra": int((signed <= 0).sum()),
        "signed_volume_mm3": float(signed.sum()),
        "exact_volume_mm3": exact,
        "relative_volume_error": float(abs(signed.sum() / exact - 1)),
        "mmg_quality": _percentiles(quality),
        "boundary_triangle_mmg": _percentiles(triangle_quality(points[surface])),
        "cell_min_dihedral_degrees": _percentiles(angles.min(axis=0)),
        "cell_max_dihedral_degrees": _percentiles(angles.max(axis=0)),
        **geometry,
        **topology,
        "valid": bool(valid),
    }
