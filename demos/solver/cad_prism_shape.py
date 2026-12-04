# Copyright (c) 2026 Kevin Marchais
"""Measure corner-simplex mean ratios on the solver study meshes."""

import argparse
from itertools import combinations
from pathlib import Path

import meshers
import numpy as np
from cad_cubic import tet
from meshers import _cad_profile  # ruff: ignore[import-private-name] - Read the CAD cap tag used by the native prism mesher.

from demos.solver.reporting import write_json_line

COARSE_SIZE_MM = 4


def measure(
    path: Path,
    size: float,
    route: str,
    plate: bool,  # ruff: ignore[boolean-type-hint-positional-argument] - Preserve positional replay arguments.
) -> dict[str, object]:
    """Return cap and tetrahedron mean-ratio quantiles and the minimum corner determinant."""
    layers = 1 if size == COARSE_SIZE_MM else 3
    if route == "gmsh":
        xyz, cells, faces, tags = tet.gmsh_quadratic(
            path,
            size,
            import_options={"Mesh.SecondOrderLinear": int(plate)},
        )
    else:
        mesh = meshers.generate_cad(
            path,
            size=size,
            order=1 if plate else 2,
            method="prism",
            axial_layers=None if plate else layers,
        )
        xyz, cells, faces, tags = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    cap = _cad_profile.read_profile(path, size, 100000)[-1][0]
    tri = xyz[faces[tags == cap, :3]]
    edges = np.roll(tri, -1, axis=1) - tri
    tri_ratio = (
        2
        * np.sqrt(3)
        * np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)
        / (edges**2).sum(axis=(1, 2))
    )
    t = xyz[cells[:, :4]]
    det = np.linalg.det(t[:, 1:] - t[:, :1])
    lengths2 = sum(((t[:, i] - t[:, j]) ** 2).sum(axis=1) for i, j in combinations(range(4), 2))
    tet_ratio = 12 * np.cbrt(det / 2) ** 2 / lengths2
    return {
        "cap_tag": cap,
        "elements": len(t),
        "cap_triangles": len(tri),
        "cap_ratio_min_p01_p05": np.quantile(tri_ratio, [0, 0.01, 0.05]).tolist(),
        "tet_ratio_min_p01_p05": np.quantile(tet_ratio, [0, 0.01, 0.05]).tolist(),
        "minimum_corner_determinant_mm3": float(det.min()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("size", type=float)
    parser.add_argument("route", choices=("gmsh", "prism"))
    args = parser.parse_args()
    write_json_line(measure(args.path, args.size, args.route, plate=args.path.stem == "plate"))
