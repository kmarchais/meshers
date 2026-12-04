# Copyright (c) 2026 Kevin Marchais

"""Cut a convex CAD solid with its oriented face planes."""

from __future__ import annotations

import math
from dataclasses import replace
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepGProp import BRepGProp
from OCP.GeomAbs import GeomAbs_Line, GeomAbs_Plane
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FORWARD, TopAbs_REVERSED, TopAbs_VERTEX
from OCP.TopoDS import TopoDS

from . import _meshers
from ._cad_hex_grid import mapped_grid
from ._cad_import import LINEAR_MM, index_shapes, read_solid
from .intersection import _MAX_GRID_CELLS, _MIN_GRID_CELLS, generate_intersection
from .mesh import HexMesh

if TYPE_CHECKING:
    from pathlib import Path

    from OCP.TopoDS import TopoDS_Face, TopoDS_Solid

    from .mesh import Mesh
    from .volume import Field


def _supports(
    solid: TopoDS_Solid,
    faces: list[TopoDS_Face],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if len(faces) > _meshers.MAX_CONSTRAINTS:
        msg = f"This build accepts at most {_meshers.MAX_CONSTRAINTS} polyhedral CAD faces"
        raise ValueError(msg)
    if any(
        BRepAdaptor_Curve(TopoDS.Edge_s(edge)).GetType() != GeomAbs_Line
        for edge in index_shapes(solid, TopAbs_EDGE)
    ):
        msg = "Polyhedral CAD requires straight edges and planar faces"
        raise ValueError(msg)
    vertices = index_shapes(solid, TopAbs_VERTEX)
    xyz = np.array([BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)).Coord() for v in vertices])
    origins, normals = [], []
    for face in faces:
        surface = BRepAdaptor_Surface(face)
        if surface.GetType() != GeomAbs_Plane or face.Orientation() not in {
            TopAbs_FORWARD,
            TopAbs_REVERSED,
        }:
            msg = "Polyhedral CAD requires oriented planar faces"
            raise ValueError(msg)
        plane = surface.Plane().Position()
        normal = plane.XDirection().Crossed(plane.YDirection())
        if face.Orientation() == TopAbs_REVERSED:
            normal.Reverse()
        origin = plane.Location().Coord()
        distances = (xyz - origin) @ normal.Coord()
        incident = np.zeros(len(xyz), dtype=bool)
        incident[[vertices.FindIndex(v) - 1 for v in index_shapes(face, TopAbs_VERTEX)]] = True
        if not np.all(abs(distances[incident]) <= LINEAR_MM) or np.any(
            distances[~incident] > LINEAR_MM,
        ):
            msg = "Each oriented face must support the entire convex CAD solid"
            raise ValueError(msg)
        if not np.all(distances[~incident] < -LINEAR_MM):
            msg = "Coplanar split faces or unresolved vertices make CAD face labels ambiguous"
            raise ValueError(msg)
        origins.append(origin)
        normals.append(normal.Coord())
    return xyz, np.array(origins), np.array(normals)


def _plane_field(origin: np.ndarray, normal: np.ndarray) -> Field:
    px, py, pz = origin
    a, b, c = normal

    def distance(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
        return (x - px) * a + (y - py) * b + (z - pz) * c

    return distance


def _grid(xyz: np.ndarray, size: float, budget: int) -> tuple[list[float], list[int]]:
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    # Leave room for the cut at vertices on the bounding box.
    # The Rust cutter allocates the full BCC background before clipping it.
    cells = []
    for extent in hi - lo:
        ratio = float(extent) / size
        if not ratio <= _MAX_GRID_CELLS - 1:
            msg = "Polyhedral background grid exceeds its 128-interval per-axis budget"
            raise ValueError(msg)
        cells.append(max(_MIN_GRID_CELLS, math.ceil(ratio) + 1))
    if 12 * math.prod(cells) > budget:
        msg = "Polyhedral background grid exceeds the tetrahedron budget"
        raise ValueError(msg)
    pad = np.minimum(hi - lo, size) / 2
    return np.column_stack((lo - pad, hi + pad)).ravel().tolist(), cells


def _boundary_tags(mesh: Mesh | HexMesh, origins: np.ndarray, normals: np.ndarray) -> np.ndarray:
    if mesh.constraint_masks is None:
        msg = "Polyhedral cutter returned no face labels"
        raise _meshers.MeshingError(msg)
    vertex_masks = mesh.constraint_masks[mesh.surface]
    masks = np.bitwise_and.reduce(vertex_masks, axis=1, keepdims=True).ravel()
    bits = np.left_shift(np.uint32(1), np.arange(len(normals), dtype=np.uint32))
    if not np.array_equal(np.unique(masks), bits):
        msg = "Every surface face must belong to one CAD face and all faces must be present"
        raise _meshers.MeshingError(msg)
    indices = np.searchsorted(bits, masks)
    boundary = mesh.points[np.unique(mesh.surface)]
    if any(np.any((boundary - p) @ n > LINEAR_MM) for p, n in zip(origins, normals, strict=True)):
        msg = "Surface vertices extend outside the convex CAD solid"
        raise _meshers.MeshingError(msg)
    triangles = mesh.points[mesh.surface]
    n = normals[indices]
    residual = np.einsum("ijk,ik->ij", triangles - origins[indices, None, :], n)
    winding = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    if not np.all(abs(residual) <= LINEAR_MM) or not np.all(np.einsum("ij,ij->i", n, winding) > 0):
        msg = "Surface faces do not match their oriented CAD planes"
        raise _meshers.MeshingError(msg)
    return (indices + 1).astype(np.uint32)


def mesh_polyhedron(
    path: Path,
    size: float,
    budget: int,
    *,
    method: str,
    order: int = 1,
) -> Mesh | HexMesh:
    """Import one convex polyhedron and clip its oriented face halfspaces.

    Returns:
        A Tet4, straight-sided Tet10 or trilinear Hex8 mesh with original one-based CAD face labels.

    Raises:
        ValueError: The solid or the requested background grid cannot be admitted.
        MeshingError: The returned mesh fails a label, geometry or topology check.
    """
    start = perf_counter()
    solid, faces = read_solid(path)
    xyz, origins, normals = _supports(solid, faces)
    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, properties, OnlyClosed=True)
    cad_volume = properties.Mass()
    if not math.isfinite(cad_volume) or cad_volume <= 0:
        msg = "Expected a positive signed CAD volume"
        raise ValueError(msg)
    imported = perf_counter()
    if method in {"mapped", "mapped-hex8"}:
        mesh = mapped_grid(xyz, origins, normals, size, budget, hex8=method == "mapped-hex8")
    else:
        bounds, cells = _grid(xyz, size, budget)
        fields = {
            f"face{i}": _plane_field(p, n)
            for i, (p, n) in enumerate(zip(origins, normals, strict=True), start=1)
        }
        mesh = generate_intersection(
            fields,
            bounds=bounds,
            cells=cells,
            max_tetrahedra=budget,
        )
        mesh.diagnostics["background_cells"] = cells
    if not math.isclose(mesh.diagnostics["volume"], cad_volume, rel_tol=1e-7):
        msg = "Signed mesh volume disagrees with the convex CAD solid"
        raise _meshers.MeshingError(msg)
    mesh.diagnostics.update(
        backend=f"cad-{method}",
        cad_import_seconds=imported - start,
        cad_volume=cad_volume,
        polyhedral_constraints=len(faces),
    )
    if isinstance(mesh, HexMesh):
        if not np.array_equal(mesh.boundary_tags, _boundary_tags(mesh, origins, normals)):
            msg = "Mapped quad tags disagree with their CAD supports"
            raise _meshers.MeshingError(msg)
        return mesh
    mesh = replace(
        mesh,
        boundary_tags=_boundary_tags(mesh, origins, normals),
        constraint_face_tags=tuple(range(1, len(faces) + 1)),
        parameters=None,
        periodic_transforms=None,
    )

    return mesh if order == 1 else _quadratic(mesh, cad_volume)


def _quadratic(mesh: Mesh, cad_volume: float) -> Mesh:
    topology = _meshers.edge_nodes(len(mesh.points), mesh.tetrahedra, mesh.surface)
    a, b = topology["edges"].T
    points = np.vstack((mesh.points, (mesh.points[a] + mesh.points[b]) / 2))
    tets = topology["tetrahedra"]
    volume = _meshers.quadratic_volumes(points, tets)
    if not np.all(volume > 0) or not math.isclose(volume.sum(), cad_volume, rel_tol=1e-7):
        msg = "Quadratic volume disagrees with the convex CAD solid"
        raise _meshers.MeshingError(msg)
    masks = mesh.constraint_masks
    if masks is None:
        msg = "Quadratic CAD mesh requires the parent's face labels"
        raise _meshers.MeshingError(msg)
    return replace(
        mesh,
        points=points,
        tetrahedra=tets,
        surface=topology["surface"],
        constraint_masks=np.concatenate((masks, masks[a] & masks[b])),
        diagnostics={
            **mesh.diagnostics,
            "linear_volume": mesh.diagnostics["volume"],
            "volume": float(volume.sum()),
        },
    )
