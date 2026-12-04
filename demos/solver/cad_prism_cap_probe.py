# Copyright (c) 2026 Kevin Marchais
"""Inspect cap constraints and rotate the native triangulator's input basis."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
from meshers import _cad_profile as profile  # ruff: ignore[import-private-name] - Probe the native triangulator with the original profile constraints.
from meshers import _meshers  # ruff: ignore[import-private-name] - Probe the native triangulator with the original profile constraints.

from demos.solver.reporting import write_json_line
from tools.cad_benchmark import _digest  # ruff: ignore[import-private-name] - Probe the native triangulator with the original profile constraints.


def _cap_ratios(result: dict, cap: int) -> np.ndarray:
    triangles = result["surface"][result["boundary_tags"] == cap]
    points = result["points"][triangles]
    edges = np.roll(points, -1, axis=1) - points
    area2 = np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)
    return 2 * np.sqrt(3) * area2 / (edges**2).sum(axis=(1, 2))


def probe(path: Path, size: float = 1.125) -> dict[str, object]:
    """Return cap shape quantiles for the original and rotated triangulation frames."""
    origin, u, v, sweep, xy, segments, tags, caps = profile.read_profile(path, size, 100000)
    rows = []
    for angle in (0, 0.37):
        c, s = np.cos(angle), np.sin(angle)
        rotation = np.array([[c, -s], [s, c]])
        basis = rotation.T @ np.array([u, v])
        result = _meshers.mesh_cad_prism(
            origin,
            *basis,
            sweep,
            xy @ rotation,
            segments,
            tags,
            caps,
            size,
            100000,
            None,
            3,
        )
        shape = _cap_ratios(result, caps[0])
        rows.append(
            {
                "angle": angle,
                "triangles": len(shape),
                "mean_ratio_min_p01_p05": np.quantile(shape, [0, 0.01, 0.05]).tolist(),
            },
        )
    return {"sha256": _digest(path), "wall_segments": Counter(tags), "rotations": rows}


if __name__ == "__main__":
    write_json_line(probe(Path(sys.argv[1]), *map(float, sys.argv[2:])))
