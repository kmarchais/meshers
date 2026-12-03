# Copyright (c) 2026 Kevin Marchais

"""Pressure test of the CAD tube, in mm, N and MPa.

The bore (radius 3 mm) carries 1 MPa normal pressure. The outer wall (radius
5 mm) is traction-free. Both ends at z=0 and z=4 mm slide in their planes
(u_z=0, zero shear traction). The exact 3D solution is therefore in plane
strain. Three additional in-plane constraints remove rigid motion. The
material is isotropic and linearly elastic, with E=1000 MPa and nu=0.25.

For internal pressure p and radii a,b, the Lamé stresses are A-B/r² and
A+B/r² in the radial and hoop directions, with A=p*a²/(b²-a²), B=A*b².
Plane strain gives u(r)=(1+nu)*((1-2*nu)*A*r+B/r)/E. To first order, the
bore volume increases by 2*pi*a*height*u(a). The Tet4 measurement integrates
the computed normal displacement over the loaded triangular facets.

From the repository root, run the independent polar-mesh check with
`python -m pytest tools/tests/test_cad_tube.py`. For a mesh from either CAD
route, call `solve_tube(points, tetrahedra, surface, boundary_tags)`.
"""

from __future__ import annotations

import sys
import time
from datetime import UTC, datetime
from typing import TYPE_CHECKING

import numpy as np
import scipy
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.linalg import cg

from demos.solver.solver_checks import require
from tools.benchmark_hardware import hardware_snapshot

if TYPE_CHECKING:
    from numpy.typing import ArrayLike, NDArray

if sys.platform == "win32":
    import psutil
else:
    import resource

INNER, OUTER, HEIGHT = 3.0, 5.0, 4.0
PRESSURE, YOUNG, POISSON = 1.0, 1000.0, 0.25
GEOMETRY_ATOL = 1e-6  # mm, for CAD vertices and planes
RESIDUAL_ATOL = 1e-8  # N, Euclidean norm
CG_ATOL = 1e-10  # N, tighter than the independent equilibrium check
FACE_CORNERS = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]
SPACE_DIM = 3
TET_NODES = 4
MAX_FACE_OWNERS = 2
CG_MAXITER = 10000


def _indices(data: ArrayLike, width: int, nodes: int) -> NDArray[np.intp]:
    indices = np.asarray(data)
    require(
        indices.shape[1:] == (width,) and len(indices) > 0,
        f"Expected a nonempty array of {width}-node cells",
    )
    require(
        indices.dtype.kind in "iu" and np.min(indices) >= 0 and np.max(indices) < nodes,
        "Expected integer, zero-based indices into points",
    )
    return indices.astype(np.intp, copy=False)


def _exterior(
    cells: NDArray[np.intp],
    surface: NDArray[np.intp],
    boundary_tags: ArrayLike,
) -> tuple[NDArray[np.intp], NDArray[np.integer]]:
    tags = np.asarray(boundary_tags)
    require(
        tags.shape == (len(surface),) and tags.dtype.kind in "iu" and np.all(tags > 0),
        "Each surface triangle needs one positive integer boundary tag",
    )

    # Reconstruct the exterior, preserving its orientation from positive Tet4s.
    faces = cells[:, FACE_CORNERS].reshape(-1, 3)
    keys, first, counts = np.unique(
        np.sort(faces, axis=1),
        axis=0,
        return_index=True,
        return_counts=True,
    )
    require(np.max(counts) <= MAX_FACE_OWNERS, "Nonmanifold tetrahedral face")
    exterior = counts == 1
    supplied = np.sort(surface, axis=1)
    order = np.lexsort(supplied.T[::-1])
    require(
        np.array_equal(supplied[order], keys[exterior]),
        "Tagged triangles must cover the entire tetrahedral exterior exactly once",
    )
    return faces[first[exterior]], tags[order]


def _patches(
    points: NDArray[np.float64],
    faces: NDArray[np.intp],
    tags: NDArray[np.integer],
) -> tuple[NDArray[np.intp], NDArray[np.intp], dict[str, int]]:
    coords = points[faces]
    z = coords[:, :, 2]
    radius = np.linalg.norm(coords[:, :, :2], axis=2)
    bottom = np.all(np.abs(z) <= GEOMETRY_ATOL, axis=1)
    top = np.all(np.abs(z - HEIGHT) <= GEOMETRY_ATOL, axis=1)
    side = ~(bottom | top)
    inner = side & np.all(np.abs(radius - INNER) <= GEOMETRY_ATOL, axis=1)
    outer = side & np.all(np.abs(radius - OUTER) <= GEOMETRY_ATOL, axis=1)
    require(np.all(~side | inner | outer), "Exterior triangle vertices lie off the CAD walls")
    ids = {}
    for name, mask in (("inner", inner), ("outer", outer), ("bottom", bottom), ("top", top)):
        labels = np.unique(tags[mask])
        require(len(labels) == 1, f"Expected one tag on the complete {name} patch")
        ids[name] = int(labels[0])
    require(len(set(ids.values())) == len(ids), "A boundary tag spans distinct physical patches")
    caps = faces[(tags == ids["top"]) | (tags == ids["bottom"])]
    return faces[tags == ids["inner"]], np.unique(caps), ids


def _stiffness(
    points: NDArray[np.float64],
    cells: NDArray[np.intp],
    *,
    young: float = YOUNG,
    poisson: float = POISSON,
) -> tuple[csr_matrix, float]:
    xyz = points[cells]
    jac = xyz[:, 1:] - xyz[:, :1]
    volume = np.linalg.det(jac) / 6
    require(np.all(volume > 0), "Nonpositive tetrahedron volume")
    gradients = np.empty((len(cells), TET_NODES, SPACE_DIM))
    gradients[:, 1:] = np.linalg.inv(jac).transpose(0, 2, 1)
    gradients[:, 0] = -gradients[:, 1:].sum(axis=1)
    mu = young / (2 * (1 + poisson))
    lam = 2 * mu * poisson / (1 - 2 * poisson)
    dot = np.einsum("tia,tja->tij", gradients, gradients)
    blocks = (
        lam * np.einsum("tia,tjb->tiajb", gradients, gradients)
        + mu * np.einsum("tib,tja->tiajb", gradients, gradients)
        + mu * np.einsum("tij,ab->tiajb", dot, np.eye(3))
    ) * volume[:, None, None, None, None]
    dofs = (3 * cells[:, :, None] + np.arange(3)).reshape(-1, 12)
    rows, cols = np.broadcast_arrays(dofs[:, :, None], dofs[:, None, :])
    ndof = 3 * len(points)
    stiffness = coo_matrix((blocks.ravel(), (rows.ravel(), cols.ravel())), shape=(ndof, ndof))
    return stiffness.tocsr(), float(volume.min())


def _pins(points: NDArray[np.float64], cap_nodes: NDArray[np.intp]) -> list[int]:
    # Pin x and y at one node. At the second, pin the component with the largest
    # displacement under a unit in-plane rotation about the first node.
    anchor = cap_nodes[0]
    offset = np.abs(points[cap_nodes, :2] - points[anchor, :2])
    second, axis = np.unravel_index(offset.argmax(), offset.shape)
    return [3 * anchor, 3 * anchor + 1, 3 * cap_nodes[second] + 1 - axis]


def _linear_solve(
    stiffness: csr_matrix,
    force: NDArray[np.float64],
    caps: NDArray[np.intp],
    pins: list[int],
    assembly_start: float,
) -> tuple[NDArray[np.float64], dict[str, float | int]]:
    free = np.ones(force.size, dtype=bool)
    free[3 * caps + 2] = False
    free[pins] = False
    reduced = stiffness[free][:, free]
    preconditioner = diags(1 / reduced.diagonal())
    solve_start = time.perf_counter()
    displacement = np.zeros_like(force)
    displacement[free], info = cg(
        reduced,
        force[free],
        M=preconditioner,
        atol=CG_ATOL,
        rtol=0,
        maxiter=CG_MAXITER,
    )
    solve_seconds = time.perf_counter() - solve_start
    # Physical reactions are allowed only on end-cap axial DOFs. A reaction at
    # an in-plane gauge pin indicates a non-equilibrated pressure or bad solve.
    free_dofs = int(free.sum())
    free[pins] = True
    internal_force = stiffness @ displacement
    residual = float(np.linalg.norm((internal_force - force)[free]))

    return displacement.reshape(-1, 3), {
        "free_dofs": free_dofs,
        "assembly_seconds": solve_start - assembly_start,
        "solve_seconds": solve_seconds,
        "cg_status": int(info),
        "absolute_residual_n": residual,
        "energy_Nmm": float(displacement @ internal_force / 2),
    }


def _pressure_solution(
    xyz: NDArray[np.float64],
    cells: NDArray[np.intp],
    bore: NDArray[np.intp],
    caps: NDArray[np.intp],
) -> tuple[NDArray[np.float64], float, dict[str, float | int]]:
    assembly_start = time.perf_counter()
    stiffness, min_volume = _stiffness(xyz, cells)
    verts = xyz[bore]
    # Minus solid outward normal times area, pointing from fluid into solid.
    area = np.cross(verts[:, 2] - verts[:, 0], verts[:, 1] - verts[:, 0]) / 2
    require(
        np.all((area[:, :2] * verts[:, :, :2].mean(axis=1)).sum(axis=1) > 0),
        "Bore face normal points away from the solid",
    )
    force = np.zeros_like(xyz)
    np.add.at(force, bore, PRESSURE * area[:, None, :] / 3)
    displacement, stats = _linear_solve(
        stiffness,
        force.ravel(),
        caps,
        _pins(xyz, caps),
        assembly_start,
    )
    stats["minimum_signed_volume_mm3"] = min_volume
    return displacement, float(np.sum(area * displacement[bore].mean(axis=1))), stats


def _peak_rss_bytes() -> int:
    if sys.platform == "win32":
        return psutil.Process().memory_info().peak_wset
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def _lame_bore_expansion() -> float:
    a_stress = PRESSURE * INNER**2 / (OUTER**2 - INNER**2)
    b_stress = a_stress * OUTER**2
    u_inner = (1 + POISSON) / YOUNG * ((1 - 2 * POISSON) * a_stress * INNER + b_stress / INNER)
    return 2 * np.pi * INNER * HEIGHT * u_inner


def solve_tube(
    points: ArrayLike,
    tetrahedra: ArrayLike,
    surface: ArrayLike,
    boundary_tags: ArrayLike,
    *,
    relative_tolerance: float = 0.01,
) -> dict[str, object]:
    """Solve 3D small-strain Tet4 elasticity on the four tagged CAD faces.

    Supply coordinates in mm, zero-based positive-orientation Tet4 connectivity,
    exterior triangles in either winding and their positive face IDs. Each wall
    and cap must have a distinct ID. Boundary vertices must lie on their CAD
    patch within 1e-6 mm. Invalid input raises ValueError. By default the
    accepted error in bore volume change is 1%.

    Returns:
        Mesh and solver costs, measured and analytical volume changes, the
        absolute equilibrium residual in N and a joint acceptance flag.
        fea_seconds includes boundary verification, assembly, CG and evaluation
        of the residual and volume change. Peak RSS covers the process lifetime.
        Use a fresh process for each timed case.
    """
    start = time.perf_counter()
    xyz = np.asarray(points, dtype=np.float64)
    require(
        xyz.shape[1:] == (SPACE_DIM,) and np.isfinite(xyz).all(),
        "Expected finite 3D points",
    )
    require(np.isfinite(relative_tolerance) and relative_tolerance >= 0, "Invalid QoI tolerance")
    cells = _indices(tetrahedra, TET_NODES, len(xyz))
    triangles = _indices(surface, SPACE_DIM, len(xyz))
    require(len(np.unique(cells)) == len(xyz), "Points include unused Tet4 nodes")
    bore, caps, ids = _patches(xyz, *_exterior(cells, triangles, boundary_tags))
    _, measured, stats = _pressure_solution(xyz, cells, bore, caps)
    reference = _lame_bore_expansion()
    absolute_error = abs(measured - reference)
    error = absolute_error / reference
    return {
        "accepted": bool(
            stats["cg_status"] == 0
            and stats["absolute_residual_n"] <= RESIDUAL_ATOL
            and error <= relative_tolerance,
        ),
        "nodes": len(xyz),
        "tetrahedra": len(cells),
        "surface_triangles": len(triangles),
        "boundary_tags": ids,
        **stats,
        "fea_seconds": time.perf_counter() - start,
        "pressure_mpa": PRESSURE,
        "young_modulus_mpa": YOUNG,
        "poisson_ratio": POISSON,
        "process_peak_rss_bytes": _peak_rss_bytes(),
        "cg_atol_n": CG_ATOL,
        "cg_rtol": 0.0,
        "cg_maxiter": CG_MAXITER,
        "absolute_residual_tolerance_n": RESIDUAL_ATOL,
        "bore_volume_change_mm3": measured,
        "reference_bore_volume_change_mm3": reference,
        "absolute_error_mm3": absolute_error,
        "absolute_tolerance_mm3": relative_tolerance * reference,
        "relative_error": error,
        "relative_tolerance": relative_tolerance,
        "hardware": hardware_snapshot(),
        "timestamp_utc": datetime.now(UTC).isoformat(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }
