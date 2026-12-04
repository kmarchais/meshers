# Copyright (c) 2026 Kevin Marchais

"""Mesh a single CAD solid from STEP or IGES."""

import math
from operator import index
from pathlib import Path
from time import perf_counter
from typing import Literal, get_args

import numpy as np

from . import _meshers
from .mesh import HexMesh, Mesh

QUADRATIC_ORDER = 2
CadMethod = Literal[
    "prism",
    "graded-prism",
    "lattice-prism",
    "annular",
    "annular-hex8",
    "polyhedral",
    "mapped",
    "mapped-hex8",
    "revolution",
    "gmsh",
    "orthogonal",
]


def generate_cad(  # ruff: ignore[too-many-arguments, too-many-branches, too-many-statements, complex-structure] - public CAD controls.
    path: str | Path,
    *,
    size: float,
    max_tetrahedra: int = 2_000_000,
    chord_tolerance: float | None = None,
    order: Literal[1, 2] = 1,
    axial_layers: int | None = None,
    rim_growth: float | None = None,
    reentrant_sizing: tuple[float, float] | None = None,
    curvature_segments: int | None = None,
    method: CadMethod = "prism",
) -> Mesh | HexMesh:
    """Mesh a single STEP or IGES solid.

    Args:
        path: STEP or IGES file containing a single watertight solid. Install
            ``meshers[cad]`` on Python 3.11 through 3.14 to use the CAD reader.
        size: Target edge spacing in millimetres. For prisms this sets the cap
            spacing and the spacing along the sweep. For polyhedra it sets the
            background grid spacing.
        max_tetrahedra: Maximum number of returned volume cells. The polyhedral
            method also applies this budget to the full background grid before clipping.
        chord_tolerance: Maximum chord sag in millimetres on analytic circular
            edges and in each circular sweep direction. The default uses at least
            24 segments per full turn.
            The target spacing still limits arc length. Imported CAD modeling
            tolerances also contribute to the distance from the original surface.
        order: Use 2 for a prism with planar or full-height cylindrical walls, an annulus,
            a ring torus, a supported sleeve, or either convex planar route.
        axial_layers: Positive number of equal-height layers for the prism method.
            Omit to derive the count from size. Cap spacing still follows size.
        rim_growth: For a lattice prism, grow the target spacing from sampled circular
            rims into the cap by this many millimetres per millimetre of distance.
            Smaller values extend the fine region. The bulk target remains ``size``.
        reentrant_sizing: For a polygonal prism, a pair (tip spacing in mm, growth
            in mm/mm). Refine where the material angle exceeds 180 degrees,
            including corners of holes. Target spacing increases linearly with
            in-plane distance to the closest such corner, up to ``size``.
            The axial layer count follows its usual setting.
        curvature_segments: For ``method="gmsh"``, request this many segments per full
            turn from the curvature size field. ``size`` remains the maximum target.
        method: The default ``"prism"`` sweeps a right or oblique prism with planar walls,
            including through-holes. Oblique prisms have matching polygonal caps joined by
            straight rails along one translation. Right prisms also support cylindrical walls.
            ``"graded-prism"`` adjusts column heights to the local rim spacing and
            relaxes cap and wall triangles to improve their shape.
            For Tet4, ``"lattice-prism"`` seeds a triangular lattice inside each
            cap and staggers the axial columns to improve tetrahedron shape.
            ``"annular"`` uses radial rows between concentric circular walls.
            Use ``"annular-hex8"`` for trilinear cells with tagged boundary quads.
            ``"revolution"`` sweeps the meridian of a complete ring torus or a
            coaxial sleeve with straight generators. The solid must clear its axis.
            Experimental ``"polyhedral"`` clips a grid at the requested spacing
            against the planes of a convex solid. Each face needs a distinct plane.
            Experimental ``"mapped"`` partitions a convex six-quadrilateral solid
            along its three families of edges. The mean edge length in each
            family sets the subdivision count. Use "mapped-hex8" to keep each block
            as one trilinear hexahedron with four-node boundary faces.
            ``"orthogonal"`` uses a conforming grid for solids whose planar faces
            lie in three perpendicular directions. It supports steps, reentrant
            corners and cavities and returns Tet4 cells.
            ``"gmsh"`` uses the optional Gmsh Python module with HXT for general
            single solids, including solids with valid cavity shells. Install it
            with ``python -m pip install gmsh`` in addition to ``meshers[cad]``.
            It supports only ``order=1``.
            Leave ``chord_tolerance``, ``axial_layers``, and ``rim_growth`` unset.
            Call it on the main thread with Gmsh uninitialized. This method checks
            the tetrahedron budget after HXT generates the mesh.

    Returns:
        Mesh with coordinates in millimetres and a positive integer boundary tag
        for each boundary facet. Tags index the imported Open CASCADE face map
        starting at one. Diagnostics include signed volume and a cell-shape measure.

    Raises:
        ValueError: Invalid method, size, budget, file type or unsupported solid.
        ModuleNotFoundError: The optional CAD reader or requested Gmsh module is unavailable.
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
    if method not in get_args(CadMethod):
        msg = f"Unsupported CAD method: {method!r}"
        raise ValueError(msg)
    if order not in {1, QUADRATIC_ORDER}:
        msg = "CAD order must be 1 or 2"
        raise ValueError(msg)
    if order != 1 and (
        method.endswith("-hex8") or method in {"lattice-prism", "gmsh", "orthogonal"}
    ):
        msg = f"{method} requires order=1"
        raise ValueError(msg)
    if method in {"gmsh", "orthogonal"} and chord_tolerance is not None:
        msg = f"method={method!r} does not support chord_tolerance"
        raise ValueError(msg)
    if curvature_segments is not None:
        if method != "gmsh":
            msg = "curvature_segments requires method='gmsh'"
            raise ValueError(msg)
        if isinstance(curvature_segments, (bool, np.bool_)):
            msg = "curvature_segments must be a positive integer"
            raise ValueError(msg)
        curvature_segments = index(curvature_segments)
        if curvature_segments <= 0:
            msg = "curvature_segments must be a positive integer"
            raise ValueError(msg)
    if reentrant_sizing is not None:
        if method != "prism":
            msg = "reentrant_sizing requires method='prism'"
            raise ValueError(msg)
        tip, growth = reentrant_sizing
        if not (
            math.isfinite(tip) and 0 < tip <= size and math.isfinite(growth) and growth > 0
        ) or any(isinstance(x, (bool, np.bool_)) for x in (tip, growth)):
            msg = "reentrant_sizing needs finite 0 < tip <= size and growth > 0"
            raise ValueError(msg)
    if rim_growth is not None:
        if method != "lattice-prism":
            msg = "rim_growth requires method='lattice-prism'"
            raise ValueError(msg)
        if (
            isinstance(rim_growth, (bool, np.bool_))
            or not math.isfinite(rim_growth)
            or rim_growth <= 0
        ):
            msg = "rim_growth must be finite and positive"
            raise ValueError(msg)
    if axial_layers is not None:
        if method != "prism":
            msg = "axial_layers requires method='prism'"
            raise ValueError(msg)
        if isinstance(axial_layers, (bool, np.bool_)):
            msg = "axial_layers must be a positive integer"
            raise ValueError(msg)
        axial_layers = index(axial_layers)
        if axial_layers <= 0:
            msg = "axial_layers must be a positive integer"
            raise ValueError(msg)
    try:  # ruff: ignore[too-many-statements-in-try-clause] - translate optional CAD import errors.
        if method == "gmsh":
            from ._cad_gmsh import mesh_gmsh  # ruff: ignore[import-outside-top-level] - optional CAD.

            return mesh_gmsh(path, size, max_tetrahedra, curvature_segments=curvature_segments)
        if method == "orthogonal":
            from ._cad_orthogonal import mesh_orthogonal  # ruff: ignore[import-outside-top-level] - optional CAD.

            return mesh_orthogonal(path, size, max_tetrahedra)
        if method in {"polyhedral", "mapped", "mapped-hex8"}:
            from ._cad_polyhedral import mesh_polyhedron  # ruff: ignore[import-outside-top-level] - optional OCP.

            return mesh_polyhedron(
                path,
                size,
                max_tetrahedra,
                method=method,
                order=order,
            )
        return _sweep(
            path,
            size,
            max_tetrahedra,
            chord_tolerance,
            method,
            order=order,
            axial_layers=axial_layers,
            rim_growth=rim_growth,
            reentrant_sizing=reentrant_sizing,
        )
    except ModuleNotFoundError as error:
        if error.name != "OCP":
            raise
        msg = "STEP and IGES import requires meshers[cad] on Python 3.11 through 3.14"
        raise ModuleNotFoundError(msg, name="OCP") from error


def _sweep(  # ruff: ignore[too-many-arguments, too-many-locals] - forwards CAD controls.
    path: Path,
    size: float,
    max_tetrahedra: int,
    chord_tolerance: float | None,
    method: str,
    *,
    order: int,
    axial_layers: int | None,
    rim_growth: float | None,
    reentrant_sizing: tuple[float, float] | None,
) -> Mesh | HexMesh:
    from ._cad_import import circle_sectors  # ruff: ignore[import-outside-top-level] - optional OCP.

    start = perf_counter()
    if method == "revolution":
        from ._cad_revolution import close_seam_phases, read_revolution  # ruff: ignore[import-outside-top-level] - optional OCP.

        meridian, torus = read_revolution(path, size, max_tetrahedra, chord_tolerance)
        outer_radius = max(r for r, _ in meridian[3])
        sectors = circle_sectors(outer_radius, chord_tolerance, max_tetrahedra)
        quadratic_sleeve = order == QUADRATIC_ORDER and torus is None
        phases = None
        if torus is None:
            step = min(size / outer_radius, math.tau / sectors)
            phases = close_seam_phases(path, meridian, step)
        imported = perf_counter()
        result = _meshers.mesh_cad_revolution(
            *meridian,
            size,
            max_tetrahedra,
            sectors,
            torus if order == QUADRATIC_ORDER else None,
            quadratic_sleeve=quadratic_sleeve,
            phases=phases,
        )
    elif method in {"annular", "annular-hex8"}:
        from ._cad_profile import read_annulus  # ruff: ignore[import-outside-top-level] - optional OCP.

        annulus = read_annulus(path)
        imported = perf_counter()
        sectors = circle_sectors(annulus[4][1], chord_tolerance, max_tetrahedra)
        if method == "annular-hex8":
            from ._cad_hex_grid import annular_hex  # ruff: ignore[import-outside-top-level] - optional CAD.

            mesh = annular_hex(annulus, size, sectors, max_tetrahedra)
            mesh.diagnostics.update(
                backend="cad-annular-hex8",
                chord_tolerance_mm=chord_tolerance,
                cad_profile_seconds=imported - start,
            )
            return mesh
        result = _meshers.mesh_cad_annulus(
            *annulus[:8],
            size,
            max_tetrahedra,
            sectors,
            order == QUADRATIC_ORDER,
        )
    else:
        from ._cad_profile import read_prism  # ruff: ignore[import-outside-top-level] - optional OCP.

        cylinders = [] if order == QUADRATIC_ORDER else None
        planar_tags: list[int] | None = [] if method in {"graded-prism", "lattice-prism"} else None
        corner_indices: list[int] = []
        profile, layers = read_prism(
            path,
            size,
            max_tetrahedra,
            chord_tolerance,
            cylinders=cylinders,
            graded_planar_tags=planar_tags,
            rim_growth=rim_growth,
            corner_sizing=(*reentrant_sizing, corner_indices)
            if reentrant_sizing is not None
            else None,
            axial_layers=axial_layers,
        )
        imported = perf_counter()
        result = _meshers.mesh_cad_prism(
            *profile,
            size,
            max_tetrahedra,
            cylinders,
            layers,
            planar_tags,
            lattice=method == "lattice-prism",
            **(
                {"corner_sizing": (corner_indices, *reentrant_sizing)}
                if reentrant_sizing is not None and reentrant_sizing[0] < size and corner_indices
                else {}
            ),
            **({"rim_growth": rim_growth} if rim_growth is not None else {}),
        )
        if reentrant_sizing is not None:
            result["diagnostics"].update(
                reentrant_corners=len(corner_indices),
                reentrant_sizing=tuple(reentrant_sizing),
            )
    if method in {"graded-prism", "lattice-prism"}:
        result["diagnostics"]["minimum_axial_intervals"] = result["diagnostics"].pop("layers")
    if rim_growth is not None:
        result["diagnostics"]["rim_growth"] = rim_growth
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
