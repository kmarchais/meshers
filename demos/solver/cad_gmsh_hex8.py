# Copyright (c) 2026 Kevin Marchais

"""Direct transfinite Hex8 reference for the six planar frustum faces."""

# ruff: file-ignore[import-private-name] - reuse the frustum repair and Hex8 certificate.
import math
from itertools import combinations
from pathlib import Path

import gmsh
import numpy as np
from meshers._hex import hex_metrics
from meshers.mesh import HexMesh

from tools.cad_benchmark import GMSH_VERSION, OPTIONS, _sew_frustum


def _grid_constraints(faces: dict, size: float) -> None:
    mesh, occ = gmsh.model.mesh, gmsh.model.occ
    # Opposite edges of each quad belong to the same grid direction.
    ends = {e: set(gmsh.model.getAdjacencies(1, e)[1]) for _, e in occ.getEntities(1)}
    groups = [{e} for e in ends]
    for face in faces:
        for a, b in combinations(gmsh.model.getAdjacencies(2, face)[1], 2):
            if ends[a].isdisjoint(ends[b]):
                joined = set.union(*(g for g in groups if a in g or b in g))
                groups = [g for g in groups if g.isdisjoint(joined)] + [joined]
        mesh.setTransfiniteSurface(face)
        mesh.setRecombine(2, face)
    if sorted(map(len, groups)) != [4, 4, 4]:
        msg = "Expected three groups of four opposite edges"
        raise ValueError(msg)
    for group in groups:
        n = math.ceil(sum(occ.getMass(1, e) for e in group) / (4 * size))
        for e in group:
            mesh.setTransfiniteCurve(e, n + 1)


def generate(path: Path, size: float) -> HexMesh:  # ruff: ignore[too-many-locals] - CAD and mesh arrays.
    """Mesh one imported six-face solid and certify the signed cell volumes.

    Returns:
        Hex8 cells with outward quads and original face labels.

    Raises:
        ValueError: Unexpected version, topology or boundary orientation.
    """
    gmsh.initialize(readConfigFiles=False)
    try:
        if gmsh.option.getString("General.Version") != GMSH_VERSION:
            msg = "Unexpected Gmsh version"
            raise ValueError(msg)
        for key, value in OPTIONS.items():
            gmsh.option.setNumber(key, value)
        occ, mesh = gmsh.model.occ, gmsh.model.mesh
        occ.importShapes(str(path))
        repair = {"imported_solids": len(occ.getEntities(3))}
        labels = {tag: tag for _, tag in occ.getEntities(2)}
        if not repair["imported_solids"]:
            labels = _sew_frustum(gmsh, repair)
        occ.synchronize()
        [(_, solid)] = occ.getEntities(3)
        center = occ.getCenterOfMass(3, solid)
        _grid_constraints(labels, size)
        mesh.setTransfiniteVolume(solid)
        mesh.generate(3)
        nodes, xyz, _ = mesh.getNodes()
        order = np.argsort(nodes)
        nodes, points = nodes[order], xyz.reshape(-1, 3)[order]

        def connectivity(dim: int, tag: int, kind: int, width: int) -> np.ndarray:
            types, _, arrays = mesh.getElements(dim, tag)
            np.testing.assert_array_equal(types, [kind])
            ids = np.searchsorted(nodes, arrays[0])
            np.testing.assert_array_equal(nodes[ids], arrays[0])
            return ids.reshape(-1, width)

        cells = connectivity(3, solid, 5, 8)
        _, bound = hex_metrics(points, cells)
        quads, tags = [], []
        masks = np.zeros(len(nodes), dtype=np.uint32)
        flips = 0
        for face, label in labels.items():
            patch = connectivity(2, face, 3, 4)
            a, b, _, d = points[patch].transpose(1, 0, 2)
            sign = np.sum(np.cross(b - a, d - a) * (a - center), axis=1)
            if np.any(sign == 0):
                msg = "Undefined boundary orientation"
                raise ValueError(msg)
            flips += int(np.sum(sign < 0))
            patch[sign < 0] = patch[sign < 0, ::-1]
            quads.append(patch)
            tags.append(np.full(len(patch), label, dtype=np.int32))
            masks[np.unique(patch)] |= 1 << (label - 1)
        diagnostics = {
            "cad_volume": occ.getMass(3, solid),
            "minimum_jacobian_bound": bound,
            "repair": repair,
            "face_map": labels,
            "reversed_quads": flips,
        }
        return HexMesh(
            points,
            cells,
            np.concatenate(quads),
            np.concatenate(tags),
            (),
            diagnostics,
            masks,
            tuple(f"face{i}" for i in range(1, 7)),
            constraint_face_tags=tuple(range(1, 7)),
        )
    finally:
        gmsh.finalize()
