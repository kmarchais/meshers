# Copyright (c) 2026 Kevin Marchais

"""Quadratic isoparametric elasticity for the tagged, plane-strain CAD tube.

The material, pressure, sliding caps, rigid-motion constraints and Lamé
reference are those in demos.solver.cad_tube. The bore pressure uses the
curved Tri6 mapping. An independent derivative of cavity volume checks the
work done by the assembled pressure load.
"""

from __future__ import annotations

# ruff: file-ignore[private-member-access] - share the linear reference problem and CAD audit helpers.
import argparse
import importlib
import json
import time
from datetime import UTC, datetime
from itertools import permutations
from pathlib import Path
from typing import TYPE_CHECKING, cast

import numpy as np
import scipy
from scipy.sparse import bsr_matrix

from demos.solver import cad_tube as linear
from demos.solver.solver_checks import require
from tools import cad_benchmark
from tools.benchmark_hardware import hardware_snapshot
from tools.performance_worker import cell_geometry

if TYPE_CHECKING:
    from collections.abc import Callable
    from types import ModuleType

    from numpy.typing import ArrayLike, NDArray
    from scipy.sparse import csr_matrix

    Indices = NDArray[np.intp]
    Floats = NDArray[np.float64]

TRI_EDGES = np.array([(0, 1), (1, 2), (2, 0)])
TET_EDGES = np.array([*TRI_EDGES, (0, 3), (1, 3), (2, 3)])
TET_NODES, TRI_NODES = 10, 6
_BATCH = 512
DISTANCE_TOL_MM = 0.1
RELATIVE_VOLUME_TOL = 0.01


def _edge_keys(corners: Indices, edges: Indices, nodes: int) -> Indices:
    a, b = corners[:, edges[:, 0]], corners[:, edges[:, 1]]
    return np.minimum(a, b) * nodes + np.maximum(a, b)


def _boundary(
    xyz: Floats,
    cells: Indices,
    triangles: Indices,
    tags: ArrayLike,
) -> tuple[Indices, Indices, dict[str, int]]:
    faces, ordered_tags = quadratic_exterior(xyz, cells, triangles, tags)
    return linear._patches(xyz, faces, ordered_tags)


def quadratic_exterior(
    xyz: Floats,
    cells: Indices,
    triangles: Indices,
    tags: ArrayLike,
) -> tuple[Indices, Indices]:
    """Reconstruct oriented Tri6 faces and check all shared midside node IDs.

    Returns:
        Oriented Tri6 connectivity and the matching CAD face tags.
    """
    corners = cells[:, :4]
    mid = cells[:, 4:].ravel()
    require(len(np.unique(cells)) == len(xyz), "Points include unused Tet10 nodes")
    require(not np.intersect1d(corners, mid).size, "A Tet10 corner is also a midside node")
    keys, first, inverse = np.unique(
        _edge_keys(corners, TET_EDGES, len(xyz)).ravel(),
        return_index=True,
        return_inverse=True,
    )
    mids = mid[first]
    require(
        np.array_equal(mids[inverse], mid) and len(np.unique(mids)) == len(keys),
        "Tet10 edges and midside nodes must have a one-to-one correspondence",
    )

    # Once the corner exterior matches exactly, every queried edge occurs in keys.
    faces, ordered_tags = linear._exterior(corners, triangles[:, :3], tags)
    supplied = keys.searchsorted(_edge_keys(triangles[:, :3], TRI_EDGES, len(xyz)))
    require(
        np.array_equal(mids[supplied], triangles[:, 3:]),
        "Tri6 midside differs from Tet10 edge",
    )
    oriented = keys.searchsorted(_edge_keys(faces, TRI_EDGES, len(xyz)))
    return np.column_stack((faces, mids[oriented])), ordered_tags


def _shape(bary: Floats, edges: Indices) -> tuple[Floats, Floats]:
    """Return the quadratic basis values and reference gradients."""
    dl = np.vstack((-np.ones(bary.shape[1] - 1), np.eye(bary.shape[1] - 1)))
    i, j = edges.T
    values = np.column_stack((bary * (2 * bary - 1), 4 * bary[:, i] * bary[:, j]))
    gradients = np.concatenate(
        (
            (4 * bary - 1)[:, :, None] * dl,
            4 * (bary[:, i, None] * dl[j] + bary[:, j, None] * dl[i]),
        ),
        axis=1,
    )
    return values, gradients


def _rule(orbits: list[tuple[tuple[float, ...], float]]) -> tuple[Floats, Floats]:
    points, weights = [], []
    for bary, weight in orbits:
        orbit = sorted(set(permutations(bary)))
        points.extend(orbit)
        weights.extend([weight] * len(orbit))
    return np.array(points), np.array(weights)


# Symmetric degree-five Keast (14 point) and degree-four Dunavant (6 point)
# rules. Orbit weights below sum to one on the respective simplex.
_TET_BARY, _TET_WEIGHTS = _rule([
    ((0.7217942490673264, *([0.0927352503108912] * 3)), 0.07349304311636195),
    ((0.0673422422100982, *([0.3108859192633006] * 3)), 0.1126879257180159),
    (((0.4544962958743504,) * 2 + (0.0455037041256496,) * 2), 0.04254602077708147),
])
_TRI_BARY, _TRI_WEIGHTS = _rule([
    ((0.816847572980459, 0.091576213509771, 0.091576213509771), 0.109951743655322),
    ((0.108103018168070, 0.445948490915965, 0.445948490915965), 0.223381589678011),
])


def _affine_cells(x: Floats) -> NDArray[np.bool_]:
    """Certify that each stored edge node is the exact real midpoint.

    Returns:
        One boolean per cell indicating exact midpoint placement on every edge.
    """
    a, b = (x[:, TET_EDGES[:, side]] for side in (0, 1))
    # FastTwoSum recovers the rounding error when the larger operand is first.
    large = np.where(abs(a) >= abs(b), a, b)
    small = np.where(abs(a) >= abs(b), b, a)
    total = large + small
    exact = (small - (total - large)) == 0
    return (exact & (total == 2 * x[:, 4:]) & np.isfinite(total)).all(axis=(1, 2))


def _stiffness(  # ruff: ignore[too-many-arguments, too-many-locals] - Assemble affine and curved blocks with independent material and quadrature controls.
    xyz: Floats,
    cells: Indices,
    *,
    young: float = linear.YOUNG,
    poisson: float = linear.POISSON,
    rule: tuple[Floats, Floats] = (_TET_BARY, _TET_WEIGHTS),
    mixed: bool = False,
) -> tuple[csr_matrix, dict[str, float]]:
    bary, weights = rule
    _, deriv = _shape(bary, TET_EDGES)
    mu = young / (2 * (1 + poisson))
    lam = 2 * mu * poisson / (1 - 2 * poisson)
    # Store one 3x3 block per adjacent node pair. Limit the quadrature tensors
    # to one batch and accumulate into these blocks before expanding to CSR.
    nodes = len(xyz)
    keys, inverse = np.unique(
        (cells[:, :, None] * nodes + cells[:, None, :]).ravel(),
        return_inverse=True,
    )
    inverse = inverse.reshape(-1, TET_NODES, TET_NODES)
    blocks = np.zeros((len(keys), 3, 3))
    total_volume = 0.0
    min_volume = min_det = np.inf
    ratios = []
    if mixed:
        # Products of P2 gradients on affine tetrahedra have degree two.
        a = (5 - np.sqrt(5)) / 20
        _, affine_deriv = _shape(np.full((4, 4), a) + np.eye(4) * (1 - 4 * a), TET_EDGES)
    for start in range(0, len(cells), _BATCH):
        batch = slice(start, start + _BATCH)
        x = xyz[cells[batch]]
        # Independent exact cubic volume rule and whole-cell Bernstein bound.
        volumes = cell_geometry(x)
        total_volume += float(volumes.sum())
        min_volume = min(min_volume, float(np.min(volumes)))
        jac = np.einsum("tni,qnr->tqir", x - x[:, :1], deriv)
        det = np.linalg.det(jac)
        min_det = min(min_det, float(det.min()))
        ratios.extend(det.min(axis=1) / det.max(axis=1))
        affine = _affine_cells(x) if mixed else np.zeros(len(x), dtype=bool)
        for mask, constant in ((~affine, False), (affine, True)):
            if not mask.any():
                continue
            if constant:
                edge_jac = (x[mask, 1:4] - x[mask, :1]).transpose(0, 2, 1)
                grad = affine_deriv @ np.linalg.inv(edge_jac)[:, None]
                weighted = np.linalg.det(edge_jac)[:, None] / 24
            else:
                curved = jac if mask.all() else jac[mask]
                grad = deriv @ np.linalg.inv(curved)
                weighted = (det if mask.all() else det[mask]) * weights / 6
            flat = grad.reshape(len(grad), grad.shape[1], TET_NODES * 3)
            gram = flat.transpose(0, 2, 1) @ (flat * weighted[:, :, None])
            gram = gram.reshape(len(grad), TET_NODES, 3, TET_NODES, 3)
            local = lam * gram + mu * gram.swapaxes(2, 4)
            dot = mu * np.einsum("tiaja->tij", gram)
            for axis in range(3):
                local[:, :, axis, :, axis] += dot
            np.add.at(
                blocks,
                inverse[batch] if mask.all() else inverse[batch][mask],
                local.transpose(0, 1, 3, 2, 4),
            )
    indices = keys % nodes
    indptr = np.searchsorted(keys, np.arange(nodes + 1) * nodes)
    matrix = bsr_matrix((blocks, indices, indptr), shape=(3 * nodes, 3 * nodes))
    return matrix.tocsr(), {
        "signed_solid_volume_mm3": total_volume,
        "minimum_signed_volume_mm3": min_volume,
        "minimum_quadrature_jacobian_mm3": min_det,
        "minimum_quadrature_jacobian_ratio": float(np.min(ratios)),
        "p05_quadrature_jacobian_ratio": float(np.percentile(ratios, 5)),
    }


def _bore_response(  # ruff: ignore[too-many-locals]
    xyz: Floats,
    cells: Indices,
    bore: Indices,
    caps: Indices,
) -> dict[str, float | int]:
    assembly_start = time.perf_counter()
    stiffness, shape_stats = _stiffness(xyz, cells)
    shape, deriv = _shape(_TRI_BARY, TRI_EDGES)
    coords = xyz[bore]
    x = shape @ coords
    tangent = np.einsum("fni,qnr->fqri", coords, deriv)
    # Exterior faces point out of the solid. Reverse the cross product to load
    # the bore from the fluid and retain the curved differential area vector.
    t1, t2 = tangent[:, :, 0], tangent[:, :, 1]
    normal = np.cross(t2, t1)
    radial = np.sum(normal[:, :, :2] * x[:, :, :2], axis=-1)
    require(np.all(radial > 0), "Bore pressure normal points away from the solid")
    weights = _TRI_WEIGHTS / 2
    force = np.zeros_like(xyz)
    np.add.at(force, bore, linear.PRESSURE * np.einsum("q,qn,fqi->fni", weights, shape, normal))
    u, stats = linear._linear_solve(
        stiffness,
        force.ravel(),
        caps,
        linear._pins(xyz, caps),
        assembly_start,
    )

    # Divergence of (x,y,0)/2 is one. Planar caps contribute zero before and
    # after displacement. Differentiate this cavity-volume flux including the
    # change of its area vectors, independently of nodal force assembly.
    ub = u[bore]
    du = np.einsum("fni,qnr->fqri", ub, deriv)
    dnormal = np.cross(du[:, :, 1], t1) + np.cross(t2, du[:, :, 0])
    flux_change = (shape @ ub)[:, :, :2] * normal[:, :, :2] + x[:, :, :2] * dnormal[:, :, :2]
    measured = float(np.einsum("q,fqi->", weights / 2, flux_change))
    pressure_work = float(np.sum(force * u) / linear.PRESSURE)
    return {
        **stats,
        **shape_stats,
        "bore_volume_mm3": float(np.einsum("q,fq->", weights / 2, radial)),
        "bore_volume_change_mm3": measured,
        "pressure_work_over_pressure_mm3": pressure_work,
        "minimum_sampled_bore_normal_radial_cosine": float(
            (
                radial / (np.linalg.norm(normal, axis=-1) * np.linalg.norm(x[:, :, :2], axis=-1))
            ).min(),
        ),
    }


def solve_tube(
    points: ArrayLike,
    tet10: ArrayLike,
    tri6: ArrayLike,
    boundary_tags: ArrayLike,
    *,
    relative_tolerance: float = 0.01,
) -> dict[str, object]:
    """Solve the pressure benchmark on a conforming VTK-order Tet10/Tri6 mesh.

    Supply mm coordinates and one distinct positive tag per CAD patch. Tri6
    faces may use either winding with the corresponding midside order. Each
    boundary node must lie on its tagged wall or cap within 1e-6 mm.

    Returns:
        The first-order bore volume change, Lamé reference, pressure work,
        residual and timings as in the Tet4 solver. The minimum reported
        determinant samples the 14 stiffness quadrature points per cell.
        Peak RSS covers the process lifetime. Time cases in fresh processes.

    """
    start = time.perf_counter()
    xyz = np.asarray(points, dtype=np.float64)
    require(xyz.shape[1:] == (3,) and np.isfinite(xyz).all(), "Expected finite 3D points")
    require(np.isfinite(relative_tolerance) and relative_tolerance >= 0, "Invalid QoI tolerance")
    cells = linear._indices(tet10, TET_NODES, len(xyz))
    triangles = linear._indices(tri6, TRI_NODES, len(xyz))
    bore, caps, ids = _boundary(xyz, cells, triangles, boundary_tags)
    stats = _bore_response(xyz, cells, bore, caps)
    measured = stats["bore_volume_change_mm3"]
    ref = linear._lame_bore_expansion()
    error = abs(measured - ref)
    work_error = abs(stats["pressure_work_over_pressure_mm3"] - measured)
    work_atol = 1e-10 * ref
    return {
        "accepted": bool(
            stats["cg_status"] == 0
            and stats["absolute_residual_n"] <= linear.RESIDUAL_ATOL
            and work_error <= work_atol
            and error <= relative_tolerance * ref,
        ),
        "nodes": len(xyz),
        "tetrahedra": len(cells),
        "surface_triangles": len(triangles),
        "boundary_tags": ids,
        **stats,
        "fea_seconds": time.perf_counter() - start,
        "pressure_mpa": linear.PRESSURE,
        "young_modulus_mpa": linear.YOUNG,
        "poisson_ratio": linear.POISSON,
        "process_peak_rss_bytes": linear._peak_rss_bytes(),
        "cg_atol_n": linear.CG_ATOL,
        "cg_rtol": 0.0,
        "cg_maxiter": linear.CG_MAXITER,
        "absolute_residual_tolerance_n": linear.RESIDUAL_ATOL,
        "pressure_work_error_mm3": work_error,
        "pressure_work_tolerance_mm3": work_atol,
        "reference_bore_volume_change_mm3": ref,
        "absolute_error_mm3": error,
        "absolute_tolerance_mm3": relative_tolerance * ref,
        "relative_error": error / ref,
        "relative_tolerance": relative_tolerance,
        "curved_jacobian_check": "positive cubic Bernstein bounds with adaptive subdivision",
        "hardware": hardware_snapshot(),
        "timestamp_utc": datetime.now(UTC).isoformat(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }


def gmsh_tube(
    size: float,
    *,
    file_format: str = "step",
    chord_tolerance: float | None = None,
) -> tuple[NDArray, ...]:
    """Generate the pinned tube using single-threaded quadratic Gmsh Delaunay.

    Returns:
        Points, Tet10 and Tri6 in VTK order, and original CAD face tags.
    """
    require(file_format in {"step", "iges"}, "Expected STEP or IGES")
    fixture = cad_benchmark.FIXTURES / f"tube.{file_format}"
    require(
        cad_benchmark._digest(fixture) == cad_benchmark._hashes()[fixture.name],
        "STEP tube hash differs from pinned fixture",
    )
    return gmsh_quadratic(fixture, size, chord_tolerance)


def gmsh_quadratic(  # ruff: ignore[too-many-arguments] - The optional sizing, preprocessing and audit hooks control separate Gmsh stages.
    fixture: Path,
    size: float,
    chord_tolerance: float | None = None,
    *,
    import_options: dict[str, int] | None = None,
    prepare: Callable[[ModuleType], None] | None = None,
    audit: Callable[[ModuleType], None] | None = None,
) -> tuple[Floats, Indices, Indices, Indices]:
    """Mesh one exchange file with the pinned quadratic Delaunay settings.

    Returns:
        Node coordinates, VTK-ordered Tet10 and Tri6 connectivity, and CAD face tags.
    """
    gmsh = importlib.import_module("gmsh")
    require(np.isfinite(size) and size > 0, "Expected a positive finite Gmsh size")
    if chord_tolerance is not None:
        require(np.isfinite(chord_tolerance) and chord_tolerance > 0, "Invalid chord tolerance")
    gmsh.initialize(readConfigFiles=False)
    try:
        version = gmsh.option.getString("General.Version")
        require(version == cad_benchmark.GMSH_VERSION, f"Unexpected libgmsh version {version}")
        for option, value in {
            **cad_benchmark.OPTIONS,
            **(import_options or {}),
            "Mesh.Algorithm3D": 1,
            "Mesh.ElementOrder": 2,
            "Mesh.MeshSizeMin": size,
            "Mesh.MeshSizeMax": size,
        }.items():
            gmsh.option.setNumber(option, value)
        gmsh.model.occ.importShapes(str(fixture))
        gmsh.model.occ.synchronize()
        if prepare is not None:
            prepare(gmsh)
        if chord_tolerance is not None:
            cad_benchmark._size_circle_edges(gmsh, size, chord_tolerance)
        mesh = gmsh.model.mesh
        mesh.generate(3)
        if audit is not None:
            audit(gmsh)
        ids, coords, _ = mesh.getNodes()
        order = np.argsort(ids)
        ids = ids[order]

        def elements(dim: int, entity: int, kind: int, width: int) -> Indices:
            types, _, nodes = mesh.getElements(dim, entity)
            require(list(types) == [kind], f"Expected Gmsh element type {kind}")
            return ids.searchsorted(nodes[0]).reshape(-1, width)

        tets = elements(3, -1, 11, TET_NODES)
        # Gmsh's last two edges are (2,3), (1,3). Verify against its local
        # element coordinates before swapping them into Meshers/VTK order.
        local = mesh.getElementProperties(11)[4].reshape(-1, 3)
        vtk = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
        require(
            np.array_equal(local[vtk][4:], local[TET_EDGES].mean(axis=1)),
            "Unexpected Gmsh Tet10 reference edge order",
        )
        surface, tags = [], []
        for _, tag in gmsh.model.getEntities(2):
            tri = elements(2, tag, 9, TRI_NODES)
            surface.append(tri)
            tags.append(np.full(len(tri), tag, dtype=np.intp))
        return coords.reshape(-1, 3)[order], tets[:, vtk], np.vstack(surface), np.concatenate(tags)
    finally:
        gmsh.finalize()


def _surface_audit(points: Floats, faces: Indices, tags: Indices) -> dict:
    # Split each curved triangle into 16 linear facets evaluated on its mapping.
    metrics = importlib.import_module("benchmarks.cad.metrics")
    divisions = 4
    ij = [(i, j) for i in range(divisions + 1) for j in range(divisions + 1 - i)]
    bary = np.array([(divisions - i - j, i, j) for i, j in ij]) / divisions
    values, _ = _shape(bary, TRI_EDGES)
    samples = (values @ points[faces]).reshape(-1, 3)
    triangles = []
    for i, j in ij:
        if i + j < divisions:
            triangles.append([ij.index(k) for k in ((i, j), (i + 1, j), (i, j + 1))])
        if i + j + 1 < divisions:
            triangles.append([ij.index(k) for k in ((i + 1, j), (i + 1, j + 1), (i, j + 1))])
    offsets = np.arange(len(faces))[:, None, None] * len(ij)
    facets = (offsets + np.array(triangles)).reshape(-1, 3)
    return metrics._face_metrics("tube", samples, facets, np.repeat(tags, len(triangles)))


def main() -> None:
    """Compare one quadratic route with the Lamé reference in a fresh process."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--route", choices=("meshers-annular", "gmsh-delaunay"), required=True)
    parser.add_argument("--format", choices=("step", "iges"), required=True)
    parser.add_argument("--size", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    fixture = cad_benchmark.FIXTURES / f"tube.{args.format}"
    digest = cad_benchmark._digest(fixture)
    require(digest == cad_benchmark._hashes()[fixture.name], "Unexpected tube fixture")
    backend = importlib.import_module("meshers" if args.route == "meshers-annular" else "gmsh")
    if args.route == "meshers-annular":
        importlib.import_module("OCP")
    start = time.perf_counter()
    if args.route == "meshers-annular":
        mesh = backend.generate_cad(fixture, size=args.size, method="annular", order=2)
        arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    else:
        arrays = gmsh_tube(args.size, file_format=args.format)
    generation = time.perf_counter() - start
    result = solve_tube(*arrays)
    audit = _surface_audit(arrays[0], arrays[2], arrays[3])
    relative_volume_error = abs(cast("float", result["signed_solid_volume_mm3"]) / (64 * np.pi) - 1)
    result["geometry"] = {
        **audit,
        "linear_facets_per_tri6": 16,
        "relative_volume_error": relative_volume_error,
    }
    result["meets_geometry_and_pressure_targets"] = (
        result["accepted"]
        and audit["all_faces_present"]
        and audit["mislabelled_triangles"] == 0
        and audit["two_sided_max_mm"] <= DISTANCE_TOL_MM
        and relative_volume_error <= RELATIVE_VOLUME_TOL
    )
    result.update(
        route=args.route,
        size_mm=args.size,
        fixture=fixture.name,
        fixture_sha256=digest,
        generation_seconds=generation,
    )
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
