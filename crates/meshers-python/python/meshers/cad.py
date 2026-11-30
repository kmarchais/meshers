# Copyright (c) 2026 Kevin Marchais

"""Mesh a single prismatic CAD solid from STEP or IGES."""

import math
from operator import index
from pathlib import Path
from time import perf_counter
from typing import Literal

import numpy as np

from . import _meshers
from .mesh import Mesh


def generate_cad(
    path: str | Path,
    *,
    size: float,
    max_tetrahedra: int = 2_000_000,
    method: Literal["prism", "annular"] = "prism",
) -> Mesh:
    """Generate linear tetrahedra on a right prism, including through-holes.

    Args:
        path: STEP or IGES file containing a single watertight solid. Install
            ``meshers[cad]`` on Python 3.11 through 3.14 to use the CAD reader.
        size: Target edge spacing in millimetres. Smaller values resolve curves
            with shorter chords and add layers along the extrusion direction.
        max_tetrahedra: Maximum number of returned volume cells.
        method: ``prism`` refines the cap with constrained Delaunay triangles.
            ``annular`` fits radial rows of triangles between concentric circular walls.

    Returns:
        Mesh with coordinates in millimetres and a positive integer boundary tag
        for each surface triangle. Tags index the imported Open CASCADE face map
        starting at one. Diagnostics include signed volume, minimum MMG quality
        and the number of layers. Each CAD face retains its own boundary tag.

    Raises:
        ValueError: Invalid size, budget, file type, or unsupported solid.
        ModuleNotFoundError: The optional CAD reader is unavailable.
    """
    if method not in {"prism", "annular"}:
        msg = "CAD method must be prism or annular"
        raise ValueError(msg)
    path = Path(path)
    if path.suffix.lower() not in {".step", ".stp", ".iges", ".igs"}:
        msg = "expected a STEP or IGES file"
        raise ValueError(msg)
    if not math.isfinite(size) or size <= 0:
        msg = "size must be finite and positive"
        raise ValueError(msg)
    max_tetrahedra = index(max_tetrahedra)
    if not 0 < max_tetrahedra <= np.iinfo(np.intp).max:
        msg = "max_tetrahedra must be a positive platform-sized integer"
        raise ValueError(msg)
    try:
        from . import _cad_profile  # ruff: ignore[import-outside-top-level] - load Open CASCADE on demand.
    except ModuleNotFoundError as error:
        if error.name != "OCP":
            raise
        msg = "STEP and IGES import requires meshers[cad] on Python 3.11 through 3.14"
        raise ModuleNotFoundError(msg, name="OCP") from error
    start = perf_counter()
    if method == "annular":
        annulus = _cad_profile.read_annulus(path)
        imported = perf_counter()
        result = _meshers.mesh_cad_annulus(*annulus, size, max_tetrahedra)
    else:
        profile = _cad_profile.read_profile(path, size, max_tetrahedra)
        imported = perf_counter()
        result = _meshers.mesh_cad_prism(*profile, size, max_tetrahedra)
    result["diagnostics"].update({
        "backend": f"cad-{method}",
        "cad_profile_seconds": imported - start,
        "native_mesh_seconds": perf_counter() - imported,
    })
    return Mesh(
        points=result["points"],
        tetrahedra=result["tetrahedra"],
        surface=result["surface"],
        boundary_tags=result["boundary_tags"],
        periodic_pairs=tuple(np.empty((0, 2), dtype=np.int64) for _ in range(3)),
        diagnostics=result["diagnostics"],
    )
