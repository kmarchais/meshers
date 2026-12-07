# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais

"""Build meshing challenges in millimetres and check both CAD exchanges."""

from __future__ import annotations

from math import pi, sqrt
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

from benchmarks.cad.generalization.generate import _prism, write_fixtures  # ruff: ignore[import-private-name] - identical exchange and topology checks.

if TYPE_CHECKING:
    from OCP.TopoDS import TopoDS_Shape


def _plate(outline: list[tuple[float, float]], height: float) -> tuple[TopoDS_Shape, dict]:
    shape = _prism([(x, y, 0) for x, y in outline], (0, 0, height))
    twice_area = sum(
        x * y2 - y * x2 for (x, y), (x2, y2) in zip(outline, outline[1:] + outline[:1], strict=True)
    )
    return shape, {
        "faces": len(outline) + 2,
        "shells": 1,
        "outline_xy": outline,
        "thickness_mm": height,
        "volume_mm3": height * twice_area / 2,
    }


def _reentrant_corner() -> tuple[TopoDS_Shape, dict]:
    return _plate([(0, 0), (4, 0), (4, 4), (-4, 4), (-4, -4), (0, -4)], 1)


def _sharp_notch() -> tuple[TopoDS_Shape, dict]:
    return _plate([(0, 0), (4, 0), (4, 4), (-4, 4), (-4, -4), (4, -4), (4, -4 / sqrt(3))], 1)


def _short_bevel() -> tuple[TopoDS_Shape, dict]:
    return _plate([(0, 0), (8, 0), (8, 5.975), (7.975, 6), (0, 6)], 1)


def _cross_bores() -> tuple[TopoDS_Shape, dict]:
    radius = 1.5
    solid = BRepPrimAPI_MakeBox(gp_Pnt(-4, -4, -4), 8, 8, 8).Shape()
    for origin, direction in [((-5, 0, 0), (1, 0, 0)), ((0, 0, -5), (0, 0, 1))]:
        axis = gp_Ax2(gp_Pnt(*origin), gp_Dir(*direction))
        cutter = BRepPrimAPI_MakeCylinder(axis, radius, 10).Shape()
        solid = BRepAlgoAPI_Cut(solid, cutter).Shape()
    return solid, {
        "faces": 10,
        "shells": 1,
        "shell_euler_characteristics": [-4],
        "box_side_mm": 8,
        "bore_radius_mm": radius,
        "bore_axes": ["x", "z"],
        "volume_mm3": 8**3 - 2 * 8 * pi * radius**2 + 16 * radius**3 / 3,
    }


def _ported_shell() -> tuple[TopoDS_Shape, dict]:
    outer, inner, port, offset = 5.0, 4.8, 0.35, 2.0
    dome = BRepPrimAPI_MakeSphere(outer, 0.0, pi / 2).Shape()
    shell = BRepAlgoAPI_Cut(dome, BRepPrimAPI_MakeSphere(inner).Shape()).Shape()
    axis = gp_Ax2(gp_Pnt(offset, 0, -1), gp_Dir(0, 0, 1))
    shell = BRepAlgoAPI_Cut(shell, BRepPrimAPI_MakeCylinder(axis, port, 7).Shape()).Shape()
    # Integrate the removed column height over the eccentric circular port.
    q, weights = np.polynomial.legendre.leggauss(40)
    radius = port * (q[:, None] + 1) / 2
    angle = pi * (q[None, :] + 1)
    rho2 = offset**2 + radius**2 + 2 * offset * radius * np.cos(angle)
    removed = (
        (weights @ ((np.sqrt(outer**2 - rho2) - np.sqrt(inner**2 - rho2)) * radius) @ weights)
        * pi
        * port
        / 2
    )
    return shell, {
        "faces": 4,
        "shells": 1,
        "shell_euler_characteristics": [0],
        "outer_radius_mm": outer,
        "inner_radius_mm": inner,
        "port_radius_mm": port,
        "port_x_mm": offset,
        "volume_mm3": float(2 * pi * (outer**3 - inner**3) / 3 - removed),
    }


if __name__ == "__main__":
    write_fixtures(
        Path(__file__).resolve().parent,
        {
            "reentrant-corner": _reentrant_corner,
            "sharp-v-notch": _sharp_notch,
            "short-bevel": _short_bevel,
            "cross-bores": _cross_bores,
            "ported-shell": _ported_shell,
        },
    )
