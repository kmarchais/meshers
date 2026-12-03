# Copyright (c) 2026 Kevin Marchais

"""Mesh a validated Open CASCADE solid with Gmsh's HXT algorithm."""

from __future__ import annotations

import math
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import current_thread, main_thread
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepGProp import BRepGProp
from OCP.BRepTools import BRepTools
from OCP.GProp import GProp_GProps
from OCP.TopTools import TopTools_FormatVersion_VERSION_1

from ._cad_import import LINEAR_MM, read_solid
from ._meshers import MeshingError
from .mesh import Mesh

if TYPE_CHECKING:
    from types import ModuleType

    from OCP.TopoDS import TopoDS_Face

_OPTIONS = {
    "General.Terminal": 0,
    "General.NumThreads": 1,
    "Geometry.OCCAutoFix": 0,
    "Mesh.Algorithm": 6,
    "Mesh.Algorithm3D": 10,
    "Mesh.ElementOrder": 1,
    "Mesh.MeshSizeFromCurvature": 0,
    "Mesh.RandomSeed": 1,
}
_TRI3 = 2
_TET4 = 4
_MAX_FACE_INCIDENCE = 2


def _load_gmsh() -> ModuleType:
    try:
        return import_module("gmsh")
    except ModuleNotFoundError as error:
        if error.name != "gmsh":
            raise
        msg = "method='gmsh' requires the optional Gmsh module (python -m pip install gmsh)"
        raise ModuleNotFoundError(msg, name="gmsh") from error
    except OSError as error:
        msg = f"Could not load the optional Gmsh library: {error}"
        raise ImportError(msg) from error


def _face_signature(face: TopoDS_Face) -> tuple[float, ...]:
    properties = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, properties)
    bounds = Bnd_Box()
    BRepBndLib.Add_s(face, bounds, useTriangulation=False)
    return (properties.Mass(), *properties.CentreOfMass().Coord(), *bounds.Get())


def _face_tags(
    gmsh: ModuleType,
    volume: tuple[int, int],
    faces: list[TopoDS_Face],
) -> dict[int, int]:
    boundary = gmsh.model.getBoundary([volume], combined=False, oriented=False)
    entities = set(gmsh.model.getEntities(2))
    if len(boundary) != len(faces) or set(boundary) != entities:
        msg = "Gmsh BRep import changed the CAD boundary faces"
        raise MeshingError(msg)
    signatures = np.array([_face_signature(face) for face in faces])
    tags = {}
    occ = gmsh.model.occ
    # ponytail: scan every face signature for a unique match. Index signatures if face counts grow.
    for dim, tag in boundary:
        area = occ.getMass(dim, tag)
        location = (*occ.getCenterOfMass(dim, tag), *occ.getBoundingBox(dim, tag))
        matches = np.flatnonzero(
            np.isclose(signatures[:, 0], area, rtol=1e-7, atol=0)
            & np.all(np.isclose(signatures[:, 1:], location, rtol=1e-12, atol=LINEAR_MM), axis=1),
        )
        if len(matches) != 1:
            msg = f"Gmsh face {tag} has no unique original CAD face match"
            raise MeshingError(msg)
        tags[tag] = int(matches[0]) + 1
    if len(tags) != len(faces) or len(set(tags.values())) != len(faces):
        msg = "Gmsh faces must match the original CAD face indices one-to-one"
        raise MeshingError(msg)
    return tags


def _element_nodes(gmsh: ModuleType, dim: int, entity: int, kind: int) -> np.ndarray:
    types, _, nodes = gmsh.model.mesh.getElements(dim, entity)
    if list(types) != [kind] or not len(nodes[0]):
        msg = f"Expected Gmsh element type {kind} on entity {(dim, entity)}, got {list(types)}"
        raise MeshingError(msg)
    return nodes[0]


def _mesh_arrays(gmsh: ModuleType, tags: dict[int, int], budget: int) -> Mesh:
    tet_nodes = _element_nodes(gmsh, 3, -1, _TET4).reshape(-1, 4)
    if len(tet_nodes) > budget:
        msg = f"Gmsh generated {len(tet_nodes)} tetrahedra, exceeding max_tetrahedra={budget}"
        raise MeshingError(msg)
    node_ids, coordinates, _ = gmsh.model.mesh.getNodes()
    order = np.argsort(node_ids)
    node_ids = node_ids[order]
    if not len(node_ids) or not np.all(node_ids[1:] > node_ids[:-1]):
        msg = "Expected unique Gmsh node tags"
        raise MeshingError(msg)
    points = coordinates.reshape(-1, 3)[order]

    def indices(nodes: np.ndarray) -> np.ndarray:
        local = np.searchsorted(node_ids, nodes)
        if np.any(local == len(node_ids)) or not np.array_equal(node_ids[local], nodes):
            msg = "Gmsh element references an unknown node"
            raise MeshingError(msg)
        return local.astype(np.int64, copy=False)

    tets = indices(tet_nodes)
    triangles, labels = [], []
    for tag, original in tags.items():
        nodes = _element_nodes(gmsh, 2, tag, _TRI3).reshape(-1, 3)
        triangles.append(indices(nodes))
        labels.append(np.full(len(nodes), original, dtype=np.uint32))
    surface = np.concatenate(triangles)

    used = np.zeros(len(points), dtype=bool)
    used[tets] = True
    if not np.all(used[surface]):
        msg = "Gmsh produced boundary nodes without incident tetrahedra"
        raise MeshingError(msg)
    if not np.all(used):
        compact = np.cumsum(used, dtype=np.int64) - 1
        points, tets, surface = points[used], compact[tets], compact[surface]

    diagnostics = _orient_tets(points, tets)
    return Mesh(
        points=points,
        tetrahedra=tets,
        surface=_oriented_surface(tets, surface),
        boundary_tags=np.concatenate(labels),
        periodic_pairs=tuple(np.empty((0, 2), dtype=np.int64) for _ in range(3)),
        diagnostics=diagnostics,
    )


def _orient_tets(points: np.ndarray, tets: np.ndarray) -> dict[str, float]:
    p = points[tets]
    a, b, c = np.moveaxis(p[:, 1:] - p[:, :1], 1, 0)
    determinant = np.einsum("ij,ij->i", a, np.cross(b, c))
    if not np.all(np.isfinite(determinant)) or np.any(determinant == 0):
        msg = "Gmsh produced degenerate tetrahedra"
        raise MeshingError(msg)
    flipped = determinant < 0
    tets[flipped] = tets[flipped][:, [1, 0, 2, 3]]
    edge_sum = sum(
        np.sum((p[:, i] - p[:, j]) ** 2, axis=1) for i in range(4) for j in range(i + 1, 4)
    )
    quality = np.sqrt(432) * (np.abs(determinant) / edge_sum) / np.sqrt(edge_sum)
    volume = float(np.abs(determinant).sum() / 6)
    if not math.isfinite(volume) or not np.all(quality > 0) or not np.all(np.isfinite(quality)):
        msg = "Gmsh mesh has invalid volume or tetrahedron quality"
        raise MeshingError(msg)
    return {"volume": volume, "minimum_mmg_quality": float(quality.min())}


def _oriented_surface(tets: np.ndarray, surface: np.ndarray) -> np.ndarray:
    # Gmsh's CAD face orientation and its triangle winding can differ.
    faces = tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    keys, first, counts = np.unique(
        np.sort(faces, axis=1),
        axis=0,
        return_index=True,
        return_counts=True,
    )
    boundary = counts == 1
    labeled_keys = np.sort(surface, axis=1)
    order = np.lexsort(labeled_keys[:, ::-1].T)
    keys_match = np.array_equal(labeled_keys[order], keys[boundary])
    if np.any(counts > _MAX_FACE_INCIDENCE) or not keys_match:
        msg = "Gmsh surface triangles must match the tetrahedron boundary one-to-one"
        raise MeshingError(msg)
    surface[order] = faces[first[boundary]]
    return surface


def _generate(  # ruff: ignore[too-many-arguments] - pass the solid's volume as an independent import check.
    gmsh: ModuleType,
    brep: Path,
    faces: list[TopoDS_Face],
    size: float,
    budget: int,
    *,
    cad_volume: float,
    curvature_segments: int | None,
) -> Mesh:
    gmsh.initialize(readConfigFiles=False, interruptible=False)
    for option, value in _OPTIONS.items():
        gmsh.option.setNumber(option, value)
    if "Hxt" not in gmsh.option.getString("General.BuildOptions").split():
        msg = "HXT is unavailable in this Gmsh build"
        raise MeshingError(msg)
    if curvature_segments is not None:
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_segments)
    gmsh.option.setNumber("Mesh.MeshSizeMin", size if curvature_segments is None else 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.model.occ.importShapes(str(brep))
    gmsh.model.occ.synchronize()
    volumes = gmsh.model.getEntities(3)
    if len(volumes) != 1 or not math.isclose(
        gmsh.model.occ.getMass(*volumes[0]),
        cad_volume,
        rel_tol=1e-7,
    ):
        msg = "Gmsh BRep import did not preserve the single CAD volume"
        raise MeshingError(msg)
    tags = _face_tags(gmsh, volumes[0], faces)
    started = perf_counter()
    gmsh.model.mesh.generate(3)
    generated = perf_counter()
    mesh = _mesh_arrays(gmsh, tags, budget)
    mesh.diagnostics.update(
        backend="cad-gmsh",
        gmsh_algorithm_3d="HXT",
        gmsh_version=gmsh.option.getString("General.Version"),
        gmsh_mesh_seconds=generated - started,
        curvature_segments=curvature_segments,
    )
    return mesh


def mesh_gmsh(
    path: Path,
    size: float,
    budget: int,
    *,
    curvature_segments: int | None = None,
) -> Mesh:
    """Mesh one validated CAD solid in an independent Gmsh session.

    Returns:
        First-order tetrahedra with original one-based CAD face labels.

    Raises:
        MeshingError: Gmsh cannot start an independent session or fails to mesh the solid.
        ValueError: The CAD file does not describe one valid solid.
        OSError: OCC cannot read the exchange file or write the normalized BRep.
    """
    if current_thread() is not main_thread():
        msg = "method='gmsh' requires the main thread"
        raise MeshingError(msg)
    gmsh = _load_gmsh()
    if gmsh.isInitialized():
        msg = "method='gmsh' requires Gmsh to be uninitialized"
        raise MeshingError(msg)

    started = perf_counter()
    solid, faces = read_solid(path, allow_cavities=True)
    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, properties, OnlyClosed=True)
    cad_volume = properties.Mass()
    if not math.isfinite(cad_volume) or cad_volume <= 0:
        msg = "Expected a positive signed CAD volume"
        raise ValueError(msg)
    with TemporaryDirectory(prefix="meshers-cad-") as directory:
        brep = Path(directory) / "solid.brep"
        if not BRepTools.Write_s(
            solid,
            str(brep),
            theWithTriangles=False,
            theWithNormals=False,
            theVersion=TopTools_FormatVersion_VERSION_1,
        ):
            msg = "Open CASCADE could not write the normalized CAD solid"
            raise OSError(msg)
        imported = perf_counter()
        try:
            mesh = _generate(
                gmsh,
                brep,
                faces,
                size,
                budget,
                cad_volume=cad_volume,
                curvature_segments=curvature_segments,
            )
        except Exception as error:
            # The generated Gmsh Python bindings raise plain Exception for API errors.
            if type(error) is not Exception:
                raise
            msg = f"Gmsh HXT failed: {error}"
            raise MeshingError(msg) from error
        finally:
            if gmsh.isInitialized():
                gmsh.finalize()
    mesh.diagnostics.update(cad_volume=cad_volume, cad_import_seconds=imported - started)
    return mesh
