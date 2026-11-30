# Copyright (c) 2026 Kevin Marchais

"""Mesh a single CAD solid from STEP or IGES."""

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
    chord_tolerance: float | None = None,
    method: Literal["prism", "annular", "polyhedral"] = "prism",
) -> Mesh:
    """Generate linear tetrahedra on a prismatic or convex planar CAD solid.

    Args:
        path: STEP or IGES file containing a single watertight solid. Install
            ``meshers[cad]`` on Python 3.11 through 3.14 to use the CAD reader.
        size: Target edge spacing in millimetres. For prisms this sets the cap
            spacing and layer height. For polyhedra it sets the background grid spacing.
        max_tetrahedra: Maximum number of returned volume cells. The polyhedral
            method also applies this budget to the full background grid before clipping.
        chord_tolerance: Maximum chord sag in millimetres on analytic circular
            profile edges. The default uses at least 24 segments per full turn.
            The target spacing still limits arc length. Imported CAD modeling
            tolerances also contribute to the distance from the original surface.
        method: The default ``"prism"`` sweeps a right prism, including through-holes.
            ``"annular"`` uses radial rows between concentric circular walls.
            Experimental ``"polyhedral"`` clips a grid at the requested spacing
            against the planes of a convex solid. Each face needs a distinct plane.

    Returns:
        Mesh with coordinates in millimetres and a positive integer boundary tag
        for each surface triangle. Tags index the imported Open CASCADE face map
        starting at one. Diagnostics include signed volume, minimum MMG quality
        and method-specific measurements. Each CAD face retains its own boundary tag.

    Raises:
        ValueError: Invalid method, size, budget, file type or unsupported solid.
        ModuleNotFoundError: The optional CAD reader is unavailable.
    """
    path = Path(path)
    if path.suffix.lower() not in {".step", ".stp", ".iges", ".igs"}:
        msg = "expected a STEP or IGES file"
        raise ValueError(msg)
    if not math.isfinite(size) or size <= 0:
        msg = "size must be finite and positive"
        raise ValueError(msg)
    if chord_tolerance is not None and (not math.isfinite(chord_tolerance) or chord_tolerance <= 0):
        msg = "chord_tolerance must be finite and positive"
        raise ValueError(msg)
    max_tetrahedra = index(max_tetrahedra)
    if not 0 < max_tetrahedra <= np.iinfo(np.intp).max:
        msg = "max_tetrahedra must be a positive platform-sized integer"
        raise ValueError(msg)
    if method not in {"prism", "annular", "polyhedral"}:
        msg = "CAD method must be 'prism', 'annular' or 'polyhedral'"
        raise ValueError(msg)
    try:
        if method == "polyhedral":
            from ._cad_polyhedral import mesh_polyhedron  # ruff: ignore[import-outside-top-level] - optional OCP.

            return mesh_polyhedron(path, size, max_tetrahedra)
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
        sectors = _cad_profile.annular_sectors(annulus[4][1], chord_tolerance, max_tetrahedra)
        result = _meshers.mesh_cad_annulus(
            *annulus,
            size,
            max_tetrahedra,
            sectors,
        )
    else:
        profile = _cad_profile.read_profile(path, size, max_tetrahedra, chord_tolerance)
        imported = perf_counter()
        result = _meshers.mesh_cad_prism(*profile, size, max_tetrahedra)
    result["diagnostics"].update({
        "backend": f"cad-{method}",
        "chord_tolerance_mm": chord_tolerance,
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
