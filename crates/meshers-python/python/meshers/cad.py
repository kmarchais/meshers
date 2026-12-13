# Copyright (c) 2026 Kevin Marchais

"""Mesh a single CAD solid from STEP or IGES."""

import json
import math
import sys
from operator import index
from pathlib import Path
from typing import Literal, get_args

import numpy as np

from . import _meshers
from .mesh import HexMesh, Mesh
from .surface import SurfaceMesh

_BRIDGE_SUFFIX = {"darwin": ".dylib", "win32": ".dll"}.get(sys.platform, ".so")
_BRIDGE_PATH = Path(__file__).with_name(f"meshers_cad_bridge{_BRIDGE_SUFFIX}")

QUADRATIC_ORDER = 2
CadMethod = Literal[
    "auto",
    "prism",
    "graded-prism",
    "lattice-prism",
    "annular",
    "annular-hex8",
    "polyhedral",
    "faceted",
    "mapped",
    "mapped-hex8",
    "revolution",
    "orthogonal",
]
_AUTO_ROUTES_ORDER1 = ("annular", "prism", "revolution", "orthogonal", "mapped", "polyhedral")
_AUTO_ROUTES_ORDER2 = ("annular", "prism", "revolution", "mapped", "polyhedral")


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
    method: CadMethod = "prism",
) -> Mesh | HexMesh:
    """Mesh a single STEP or IGES solid.

    Args:
        path: STEP or IGES file containing a single watertight solid in millimetres.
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
            Experimental ``"faceted"`` recovers the tagged planar boundary of a convex
            polyhedron and bisects edges longer than size. Supports Tet4 and Tet10.
            Experimental ``"polyhedral"`` clips a grid at the requested spacing
            against the planes of a convex solid. Each face needs a distinct plane.
            Experimental ``"mapped"`` partitions a convex six-quadrilateral solid
            along its three families of edges. The mean edge length in each
            family sets the subdivision count. Use "mapped-hex8" to keep each block
            as one trilinear hexahedron with four-node boundary faces.
            ``"orthogonal"`` uses a conforming grid for solids whose planar faces
            lie in three perpendicular directions. It supports steps, reentrant
            corners and cavities and returns Tet4 cells.

    Returns:
        Mesh with coordinates in millimetres and a positive integer boundary tag
        for each boundary facet. Tags index the imported Open CASCADE face map
        starting at one. Diagnostics include signed volume and a cell-shape measure.

    Raises:
        ValueError: Invalid method, size, budget, file type or unsupported solid.
        MeshingError: The mesher fails to generate valid cells and boundary labels.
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
    if order != 1 and (method.endswith("-hex8") or method in {"lattice-prism", "orthogonal"}):
        msg = f"{method} requires order=1"
        raise ValueError(msg)
    if method == "orthogonal" and chord_tolerance is not None:
        msg = f"method={method!r} does not support chord_tolerance"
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
        if axial_layers > max_tetrahedra:
            msg = "Requested layer count exceeds the tetrahedron budget"
            raise ValueError(msg)
    if method == "auto":
        routes = _AUTO_ROUTES_ORDER2 if order == QUADRATIC_ORDER else _AUTO_ROUTES_ORDER1
        last_error: ValueError | None = None
        for route in routes:
            try:
                mesh = generate_cad(
                    path,
                    size=size,
                    max_tetrahedra=max_tetrahedra,
                    chord_tolerance=None if route == "orthogonal" else chord_tolerance,
                    order=order,
                    method=route,
                )
            except ValueError as error:
                last_error = error
                continue
            else:
                mesh.diagnostics["auto_method"] = route
                return mesh
        msg = f"No built-in CAD route supports {path.name}"
        raise ValueError(msg) from last_error
    result = _meshers.generate_cad(
        path,
        method,
        size,
        max_tetrahedra,
        order,
        chord_tolerance,
        axial_layers,
        rim_growth,
        reentrant_sizing,
        _BRIDGE_PATH,
    )
    names = tuple(result["constraint_names"])
    face_tags = tuple(range(1, len(names) + 1))
    diagnostics = json.loads(result["diagnostics"])
    if reentrant_sizing is not None:
        diagnostics["reentrant_sizing"] = tuple(reentrant_sizing)
    masks = result["constraint_masks"]
    if method.endswith("-hex8"):
        if masks is None:
            msg = "CAD Hex8 mesh is missing its boundary constraint masks"
            raise _meshers.MeshingError(msg)
        return HexMesh(
            result["points"],
            result["cells"],
            result["surface"],
            result["boundary_tags"],
            (),
            diagnostics,
            masks,
            names,
            constraint_face_tags=face_tags,
        )
    return Mesh(
        result["points"],
        result["cells"],
        result["surface"],
        result["boundary_tags"],
        tuple(np.empty((0, 2), dtype=np.int64) for _ in range(3)),
        diagnostics,
        constraint_masks=masks,
        constraint_names=names,
        constraint_face_tags=face_tags,
    )


def generate_cad_surface(  # ruff: ignore[too-many-arguments] - public CAD surface controls.
    path: str | Path,
    *,
    size: float,
    tolerance: float | None = None,
    min_size: float | None = None,
    gradation: float = 0.3,
    iterations: int = 10,
    feature_angle: float = 0.0,
    max_triangles: int = 2_000_000,
) -> SurfaceMesh:
    """Mesh the boundary of a single STEP or IGES solid with triangles, keeping its edges.

    Meshers remeshes the tagged skin of its native prism, annular, revolution,
    orthogonal or convex polyhedral construction. Unsupported solids and missed
    tolerances or budgets raise ``MeshingError``. Diagnostics identify the seed method.

    Args:
        path: STEP or IGES file containing a single watertight solid in millimetres.
        size: Longest target edge in millimetres, used on flat faces.
        tolerance: Largest sampled distance in millimetres between the triangles
            and the native seed surface. Defaults to 5 % of ``size``.
        min_size: Shortest target edge in millimetres. Defaults to ``size / 20``.
        gradation: Largest growth of the target edge per unit distance.
        iterations: Remeshing passes.
        feature_angle: Angle in degrees between the normals of two triangles of one
            face above which their edge is also kept sharp. 0 keeps only the edges
            between faces.
        max_triangles: Largest number of triangles, estimated before remeshing and
            checked after.

    Returns:
        SurfaceMesh with coordinates in millimetres, triangles counter-clockwise
        seen from outside, and the one-based CAD face number of each triangle in
        ``boundary_tags``. Diagnostics include the signed volume and the sampled
        errors in both directions.

    Raises:
        ValueError: Invalid options, file type or solid.
    """
    path = Path(path)
    if path.suffix.lower() not in {".step", ".stp", ".iges", ".igs"}:
        msg = "expected a STEP or IGES file"
        raise ValueError(msg)
    iterations = index(iterations)
    max_triangles = index(max_triangles)
    if iterations < 0 or not 0 < max_triangles <= np.iinfo(np.intp).max:
        msg = "iterations must be non-negative and max_triangles a positive platform-sized integer"
        raise ValueError(msg)
    result = _meshers.generate_cad_surface(
        path,
        size,
        tolerance,
        min_size,
        gradation,
        iterations,
        feature_angle,
        max_triangles,
        _BRIDGE_PATH,
    )
    return SurfaceMesh(
        result["points"],
        result["triangles"],
        result["face_tags"],
        json.loads(result["diagnostics"]),
    )


def generate_assembly(path: str | Path, *, size: float, max_tetrahedra: int = 2_000_000) -> dict:
    """Mesh multi-solid STEP or IGES assemblies in millimetres with linear tetrahedra.

    Supports explicit solid bodies belonging to either:
    - Orthogonal assemblies sharing three perpendicular face directions in any
      3D orientation (boxes, stepped or L-shaped solids, nested cavity-filled
      inclusions, full or partial face contacts, edge/corner contacts, or
      separated solids).
    - Shared-axis right-prism assemblies with planar or cylindrical walls
      (e.g., fiber-in-matrix composites, stacked coaxial cylinders, or
      side-by-side polygonal prisms with full or partial contacts).

    Overlapping solids, loose faces or shells, and general non-prismatic curved
    assemblies raise ``ValueError``.

    Returns:
        Arrays of points, tetrahedra, zero-based solid_ids in transfer order,
        surface, boundary_tags, interfaces, interface_solids and interface_tags.
        Global face tags offset each solid's one-based local CAD face index by
        the cumulative face count of preceding solids (``6 * solid_id + local``
        for six-face boxes). Interface normals point from lower to higher solid ID.
    """
    return _meshers.generate_assembly(Path(path), size, max_tetrahedra, _BRIDGE_PATH)
