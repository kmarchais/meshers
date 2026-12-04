# Copyright (c) 2026 Kevin Marchais

"""Physical constraints and radial wall-thickness checks for the ported hemispherical shell."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from meshers._cad_import import read_solid  # ruff: ignore[import-private-name] - original CAD face tags.

from tools.cad_corpus import _cad_probes  # ruff: ignore[import-private-name] - trimmed CAD sampling.

if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path

    from meshers import Mesh

OUTER, INNER, PORT, OFFSET = 5.0, 4.8, 0.35, 2.0
SUPPORT_TOL = 1e-6
BARY_TOL = 1e-10
PARALLEL_TOL = 1e-14
HIT_TOL_MM = 1e-7


def shell_supports(path: Path) -> tuple[dict[str, Callable], dict]:
    """Identify four CAD patches by distances to their physical supports on trimmed-face samples.

    Returns:
        Named fields and a mapping from physical supports to exchange face tags.

    Raises:
        ValueError: A CAD face does not match exactly one physical support.
    """
    fields = {
        "outer": lambda x, y, z: np.sqrt(x * x + y * y + z * z) - OUTER,
        "inner": lambda x, y, z: INNER - np.sqrt(x * x + y * y + z * z),
        "port": lambda x, y, _z: PORT - np.sqrt((x - OFFSET) ** 2 + y * y),
        "equator": lambda _x, _y, z: -z,
    }
    _, faces = read_solid(path)
    patches = {}
    for tag, face in enumerate(faces, 1):
        xyz = _cad_probes(face).T
        fits = [i for i, f in enumerate(fields.values()) if np.max(abs(f(*xyz))) < SUPPORT_TOL]
        if len(fits) != 1 or (fits[0], 0) in patches:
            msg = "Unrecognized or ambiguous ported shell face"
            raise ValueError(msg)
        patches[fits[0], 0] = tag
    if len(patches) != len(fields):
        msg = "Missing shell face"
        raise ValueError(msg)
    return fields, patches


def _radii(tri: np.ndarray, rays: np.ndarray) -> np.ndarray:  # ruff: ignore[too-many-locals] - ray intersection with a tagged triangular skin.
    origin = tri[:, 0]
    a, b = tri[:, 1] - origin, tri[:, 2] - origin
    normal = np.cross(a, b)
    norm2 = (normal**2).sum(axis=1)
    u = np.cross(b, normal) / norm2[:, None]
    v = np.cross(normal, a) / norm2[:, None]
    plane = (normal * origin).sum(axis=1)
    du, dv = (u * origin).sum(axis=1), (v * origin).sum(axis=1)
    result = np.full(len(rays), np.nan)
    for i, ray in enumerate(rays):
        den = normal @ ray
        t = np.divide(plane, den, out=np.zeros_like(plane), where=abs(den) > PARALLEL_TOL)
        s = t * (u @ ray) - du
        z = t * (v @ ray) - dv
        hit = t[(t > 0) & (s >= -BARY_TOL) & (z >= -BARY_TOL) & (s + z <= 1 + BARY_TOL)]
        if len(hit) and np.ptp(hit) < HIT_TOL_MM:
            result[i] = np.mean(hit)
    return result


def thickness(path: Path, mesh: Mesh) -> dict:
    """Intersect common radial rays with each tagged spherical skin, away from the aperture.

    Returns:
        Number of complete probes and their physical thickness extrema in millimetres.
    """
    _, patches = shell_supports(path)
    cos, phi = np.meshgrid((np.arange(12) + 0.5) / 12, 2 * np.pi * (np.arange(24) + 0.37) / 24)
    sin = np.sqrt(1 - cos**2)
    rays = np.column_stack(((sin * np.cos(phi)).ravel(), (sin * np.sin(phi)).ravel(), cos.ravel()))
    xy = rays[:, :2]
    near = np.clip(OFFSET * xy[:, 0] / (xy**2).sum(axis=1), INNER, OUTER)
    rays = rays[np.linalg.norm(near[:, None] * xy - [OFFSET, 0], axis=1) > PORT + 0.08]
    radii = [
        _radii(mesh.points[mesh.surface[mesh.boundary_tags == patches[i, 0]]], rays) for i in (0, 1)
    ]
    gap = radii[0] - radii[1]
    measured = gap[np.isfinite(gap)]
    return {
        "rays": len(rays),
        "complete": len(measured),
        "minimum_mm": float(measured.min()) if len(measured) else None,
        "maximum_mm": float(measured.max()) if len(measured) else None,
        "exact_mm": OUTER - INNER,
    }
