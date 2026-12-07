# Copyright (c) 2026 Kevin Marchais

"""Partition the imported annular benchmark solid along its seam rays and their quarter turns."""

import math
from itertools import starmap
from pathlib import Path
from time import perf_counter

import gmsh
import numpy as np
from meshers._hex import hex_metrics  # ruff: ignore[import-private-name] - shared certificate.
from meshers.mesh import HexMesh
from scipy.spatial.transform import Rotation

from demos.solver.cad_tube_frame import FRAME, ORIGIN
from tools.cad_benchmark import GMSH_VERSION, OPTIONS

CAD_ATOL = 1e-8


def generate(
    path: Path,
    size: float,
    rotation: float = 0.0,
    counts: tuple[int, int, int] | None = None,
) -> HexMesh:
    """Generate a transfinite grid on the radial sectors of the fixture.

    Returns:
        Hex8 volume cells and exterior quads with the imported face IDs.

    Raises:
        ValueError: Unexpected Gmsh version or CAD surface type.
    """
    gmsh.initialize(readConfigFiles=False)
    try:
        if gmsh.option.getString("General.Version") != GMSH_VERSION:
            msg = "Unexpected Gmsh version"
            raise ValueError(msg)
        for key, value in OPTIONS.items():
            gmsh.option.setNumber(key, value)
        return _partition_and_mesh(path, size, rotation, counts)
    finally:
        gmsh.finalize()


def _partition_and_mesh(  # ruff: ignore[too-many-locals] - CAD partition and mesh diagnostics.
    path: Path,
    size: float,
    rotation: float,
    counts: tuple[int, int, int] | None,
) -> HexMesh:
    start = perf_counter()
    occ, mesh = gmsh.model.occ, gmsh.model.mesh
    occ.importShapes(str(path))
    [solid] = occ.getEntities(3)
    tilted = path.stem == "tilted-offset-tube"
    if tilted:
        occ.translate([solid], *-ORIGIN)
        turn = Rotation.from_matrix(FRAME.T).as_rotvec()
        occ.rotate([solid], 0, 0, 0, *turn, np.linalg.norm(turn))
    if rotation:
        occ.rotate([solid], 0, 0, 0, 0, 0, 1, rotation)
    occ.synchronize()
    original, areas = _original_faces()
    vertices, widths = _partition(solid)
    if counts:
        radial, angular, axial = counts
        allocated = [round(angular * width / math.tau) for width in widths]
        if min(radial, axial, *allocated) < 1 or sum(allocated) != angular:
            msg = "Angular count must round to positive sector counts summing to the total"
            raise ValueError(msg)
    else:
        angular = sum(math.ceil(round(5 * width, 9) / size) for width in widths)
        radial, axial = math.ceil(2 / size), math.ceil(4 / size)
    patches = _constraints(size, original, areas, len(widths), counts)
    setup = perf_counter() - start
    mesh.generate(3)
    result = _export(
        original,
        patches,
        vertices,
        {
            "grid_cells": [radial, angular, axial],
            "partition_setup_seconds": setup,
            "partition_face_map": patches,
        },
    )
    if tilted:
        result.points[:] = result.points @ FRAME.T + ORIGIN
    return result


def _original_faces() -> tuple[dict, dict]:
    occ = gmsh.model.occ
    # The benchmark has two full cylinders and two planar annular caps.
    original = {}
    areas = {}
    for _, face in occ.getEntities(2):
        area = occ.getMass(2, face)
        z = occ.getCenterOfMass(2, face)[2]
        kind = gmsh.model.getType(2, face)
        if kind == "Cylinder":
            radius = area / (2 * math.pi * 4)
            name = "inner" if abs(radius - 3) < CAD_ATOL else "outer"
            expected = 2 * math.pi * 4 * (3 if name == "inner" else 5)
        elif kind == "Plane":
            name = "bottom" if abs(z) < CAD_ATOL else "top"
            np.testing.assert_allclose(z, 0 if name == "bottom" else 4, atol=1e-8)
            expected = 16 * math.pi
        else:
            msg = "Unexpected tube face"
            raise ValueError(msg)
        np.testing.assert_allclose(area, expected, rtol=1e-9)
        original[name], areas[face] = face, area
    return original, areas


def _partition(solid: tuple[int, int]) -> tuple[np.ndarray, np.ndarray]:
    occ = gmsh.model.occ
    volume = occ.getMass(*solid)
    np.testing.assert_allclose(volume, math.pi * 64, rtol=1e-9)
    vertices = np.array([gmsh.model.getValue(0, tag, []) for _, tag in occ.getEntities(0)])
    angles = sorted({
        round((math.atan2(y, x) + q * math.pi / 2) % math.tau, 9) % round(math.tau, 9)
        for x, y, _ in vertices
        for q in range(4)
    })
    widths = np.diff([*angles, angles[0] + math.tau])
    cuts = []
    for angle in angles:
        corners = [
            occ.addPoint(r * math.cos(angle), r * math.sin(angle), z)
            for r, z in ((3, 0), (5, 0), (5, 4), (3, 4))
        ]
        lines = list(starmap(occ.addLine, zip(corners, corners[1:] + corners[:1], strict=True)))
        cuts.append((2, occ.addPlaneSurface([occ.addWire(lines)])))
    occ.fragment([solid], cuts)
    occ.synchronize()
    blocks = occ.getEntities(3)
    np.testing.assert_equal(len(blocks), len(widths))
    np.testing.assert_allclose(
        sorted(starmap(occ.getMass, blocks)),
        sorted(volume * widths / math.tau),
        rtol=1e-8,
    )
    return vertices, widths


def _radius(edge: int) -> float:
    vertex = gmsh.model.getAdjacencies(1, edge)[1][0]
    return np.linalg.norm(gmsh.model.getValue(0, vertex, [])[:2])


def _constraints(
    size: float,
    original: dict,
    areas: dict,
    sectors: int,
    counts: tuple[int, int, int] | None,
) -> dict:
    occ, mesh = gmsh.model.occ, gmsh.model.mesh
    for _, edge in occ.getEntities(1):
        length = occ.getMass(1, edge)
        circular = gmsh.model.getType(1, edge) == "Circle"
        if circular:
            length *= 5 / _radius(edge)
        if counts is None:
            subdivisions = math.ceil(round(length, 8) / size)
        elif circular:
            subdivisions = round(counts[1] * length / (5 * math.tau))
        else:
            subdivisions = counts[0] if math.isclose(length, 2) else counts[2]
        mesh.setTransfiniteCurve(edge, subdivisions + 1)
    patches = {}
    recovered = dict.fromkeys(areas, 0.0)
    for _, face in occ.getEntities(2):
        mesh.setTransfiniteSurface(face)
        mesh.setRecombine(2, face)
        if len(gmsh.model.getAdjacencies(2, face)[0]) == 1:
            if gmsh.model.getType(2, face) == "Cylinder":
                edge = gmsh.model.getAdjacencies(2, face)[1][0]
                label = original["inner" if abs(_radius(edge) - 3) < CAD_ATOL else "outer"]
            else:
                z = occ.getCenterOfMass(2, face)[2]
                label = original["bottom" if abs(z) < CAD_ATOL else "top"]
            recovered[label] += occ.getMass(2, face)
            patches[face] = label
    np.testing.assert_allclose(list(recovered.values()), list(areas.values()), rtol=1e-8)
    np.testing.assert_array_equal(
        sorted(patches.values()),
        sorted(list(original.values()) * sectors),
    )
    for _, block in occ.getEntities(3):
        mesh.setTransfiniteVolume(block)
    return patches


def _export(original: dict, patches: dict, vertices: np.ndarray, diagnostics: dict) -> HexMesh:  # ruff: ignore[too-many-locals] - mesh arrays.
    mesh = gmsh.model.mesh
    nodes, xyz, _ = mesh.getNodes()
    order = np.argsort(nodes)
    nodes, xyz = nodes[order], xyz.reshape(-1, 3)[order]

    def elements(dim: int, tag: int, kind: int, width: int) -> np.ndarray:
        types, _, arrays = mesh.getElements(dim, tag)
        np.testing.assert_array_equal(types, [kind])
        ids = np.searchsorted(nodes, arrays[0])
        np.testing.assert_array_equal(nodes[ids], arrays[0])
        return ids.reshape(-1, width)

    cells = elements(3, -1, 5, 8)
    _, bound = hex_metrics(xyz, cells)
    masks = np.zeros(len(nodes), dtype=np.uint32)
    faces, tags = [], []
    for face, label in patches.items():
        quads = elements(2, face, 3, 4)
        a, b, _, d = xyz[quads].transpose(1, 0, 2)
        normals = np.cross(b - a, d - a)
        if label in {original["inner"], original["outer"]}:
            sign = np.sum(normals[:, :2] * a[:, :2], axis=1)
            if label == original["inner"]:
                sign *= -1
        else:
            sign = normals[:, 2] * (1 if label == original["top"] else -1)
        quads[sign < 0] = quads[sign < 0, ::-1]
        faces.append(quads)
        tags.extend([label] * len(quads))
        masks[np.unique(quads)] |= 1 << (label - 1)
    for vertex in vertices:
        np.testing.assert_allclose(np.min(np.linalg.norm(xyz - vertex, axis=1)), 0, atol=1e-8)
    diagnostics["minimum_jacobian_bound"] = bound
    return HexMesh(
        xyz,
        cells,
        np.concatenate(faces),
        np.asarray(tags, dtype=np.int32),
        (),
        diagnostics,
        masks,
        tuple(f"face{i}" for i in range(1, 5)),
        constraint_face_tags=tuple(range(1, 5)),
    )
