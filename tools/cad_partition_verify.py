# Copyright (c) 2026 Kevin Marchais

"""Cross-check an exported partition mesh against its original STEP solid."""

import argparse
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from meshers._cad_import import read_solid  # ruff: ignore[import-private-name] - source face order.
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.gp import gp_Pnt
from OCP.GProp import GProp_GProps

VOLUME_LIMIT = 0.01


def _cyclic(triangle: tuple) -> tuple:
    """Canonicalize a triangle.

    Returns:
        Its smallest cyclic permutation in the original winding.
    """
    a, b, c = triangle
    return min((a, b, c), (b, c, a), (c, a, b))


def _verify(step: Path, archive: Path) -> None:  # ruff: ignore[too-many-locals] - keep independent checks together.
    """Check all oriented faces and volumes and sample each labelled triangle.

    Raises:
        ValueError: Connectivity, orientation, volume, or source-face checks failed.
    """
    solid, faces = read_solid(step)
    with np.load(archive) as mesh:
        points, cells, skin, tags = (
            mesh[key] for key in ("points", "tetrahedra", "surface", "boundary_tags")
        )
    for indices in (cells, skin):
        if indices.min() < 0 or indices.max() >= len(points):
            msg = "Connectivity references a missing node"
            raise ValueError(msg)
    u, v, w = (points[cells[:, i]] - points[cells[:, 0]] for i in (1, 2, 3))
    volumes = np.einsum("ij,ij->i", u, np.cross(v, w)) / 6
    uses = Counter(
        _cyclic(triangle)
        for a, b, c, d in cells
        for triangle in ((b, c, d), (a, d, c), (a, b, d), (a, c, b))
    )
    exterior = Counter({k: 1 for k in uses if _cyclic(k[::-1]) not in uses})
    if max(uses.values()) != 1 or exterior != Counter(map(_cyclic, skin)):
        msg = "Oriented tetrahedron faces disagree with each other or the skin"
        raise ValueError(msg)
    p, q, r = points[skin].transpose(1, 0, 2)
    shell_volume = np.einsum("ij,ij->i", p, np.cross(q, r)).sum() / 6
    mass = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, mass, Eps=1e-9, OnlyClosed=True)
    if (
        not np.all(volumes > 0)
        or not np.isclose(shell_volume, volumes.sum(), rtol=1e-12)
        or abs(shell_volume / mass.Mass() - 1) > VOLUME_LIMIT
    ):
        msg = "Inverted tetrahedron or signed volume mismatch"
        raise ValueError(msg)
    if set(tags) != set(range(1, len(faces) + 1)):
        msg = "Trimmed-face tag set differs from STEP"
        raise ValueError(msg)
    worst, closer = 0.0, 0
    for xyz, tag in zip(points[skin].mean(axis=1), tags, strict=True):
        vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*xyz)).Vertex()
        distances = []
        for face in faces:
            distance = BRepExtrema_DistShapeShape(vertex, face)
            if not distance.IsDone():
                msg = "OCC distance failed"
                raise ValueError(msg)
            distances.append(distance.Value())
        assigned = distances[tag - 1]
        worst = max(worst, assigned)
        closer += int(assigned > min(distances) + 1e-7)
    sys.stdout.write(
        f"{len(cells)} Tet4, signed volume {shell_volume:.9f} mm3, OCC {mass.Mass():.9f} mm3\n",
    )
    sys.stdout.write(
        f"Maximum centroid-to-tag distance {worst:.9f} mm, closer face at {closer} centroids\n",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    _verify(args.step, args.archive)
