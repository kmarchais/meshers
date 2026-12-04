# Copyright (c) 2026 Kevin Marchais

"""Compare transverse plate tension at a shared bore-stress tolerance."""

# ruff: file-ignore[private-member-access] - reuse the verified Tet10 assembly and CAD audits.
import argparse
import itertools
import json
import multiprocessing
from pathlib import Path
from time import perf_counter

import cad_plate_quadratic as plate
import numpy as np
from OCP.gp import gp_Cylinder, gp_Pln
from pueue_progress import Job
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from demos.solver import cad_tube_quadratic as tet
from demos.solver.solver_checks import require
from tools import cad_benchmark as cad
from tools.cad_tetrahedron import worker_peak_bytes

LENGTH = 12
AXIS_ALIGNMENT = 0.99
END_TOL = 1e-8
LEVELS = (12, 24, 48, 96, 192)
REFERENCE_TOL = 0.002
STRESS_TOL = 0.02


def stress_integrand(x: np.ndarray, u: np.ndarray, *, notch: bool = False) -> np.ndarray:
    """Integrate hoop strain by parts on the circular bore with weight sin²(theta).

    Returns:
        Displacement-based stress density in MPa.
    """
    radial = x[..., :2] - [4, 0 if notch else 3]
    radial /= np.linalg.norm(radial, axis=-1, keepdims=True)
    c, s = radial[..., 0], radial[..., 1]
    normal = u[..., 0] * c + u[..., 1] * s
    tangent = -u[..., 0] * s + u[..., 1] * c
    return plate.YOUNG / plate.RADIUS * (normal * s**2 - tangent * 2 * s * c)


def reference(n: int, fixture: str = "plate") -> dict:  # ruff: ignore[too-many-locals]
    """Solve the exact extrusion reduction with independent linear plane triangles.

    Returns:
        Weighted hoop stress and reference costs.
    """
    start = perf_counter()
    notch = fixture == "notch"
    corners = np.array([[0, 0], [12, 0], [12, 8], [0, 8]])
    corners = corners[[1, 2, 3, 0]] if notch else corners[[0, 1, 2, 3, 0]]
    outer = np.concatenate([
        np.linspace(a, b, n, endpoint=False) for a, b in itertools.pairwise(corners)
    ])
    if notch:
        outer = np.vstack((outer, corners[-1]))
    center = [4, 0 if notch else 3]
    directions = outer - center
    inner = center + plate.RADIUS * directions / np.linalg.norm(directions, axis=1)[:, None]
    xy = np.linspace(inner, outer, n + 1).reshape(-1, 2)
    rings = np.arange(len(xy)).reshape(n + 1, -1)
    a, d = rings[:-1], rings[1:]
    b, c = np.roll(a, -1, axis=1), np.roll(d, -1, axis=1)
    if notch:
        a, b, c, d = (v[:, :-1] for v in (a, b, c, d))
    tri = np.stack([a, d, c, a, c, b], axis=-1).reshape(-1, 3)
    p = xy[tri]
    jac = np.stack([p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]], axis=2)
    area = np.linalg.det(jac) / 2
    require(area.min() > 0, "Inverted reference triangle")
    grad = np.array([[-1, -1], [1, 0], [0, 1]]) @ np.linalg.inv(jac)
    strain = np.zeros((len(tri), 3, 6))
    strain[:, 0, ::2] = strain[:, 2, 1::2] = grad[..., 0]
    strain[:, 1, 1::2] = strain[:, 2, ::2] = grad[..., 1]
    k = (strain.swapaxes(1, 2) @ np.diag([1000, 1000, 500]) @ strain) * area[:, None, None]
    dofs = (2 * tri[:, :, None] + np.arange(2)).reshape(-1, 6)
    i, j = np.broadcast_arrays(dofs[:, :, None], dofs[:, None, :])
    matrix = coo_matrix((k.ravel(), (i.ravel(), j.ravel())), shape=(2 * len(xy),) * 2).tocsr()
    fixed = np.repeat((xy[:, 0] == 0) | (xy[:, 0] == LENGTH), 2)
    u = np.zeros((len(xy), 2))
    u[xy[:, 0] == LENGTH, 0] = 0.012
    free = ~fixed
    u.ravel()[free] = spsolve(matrix[free][:, free], -(matrix @ u.ravel())[free])
    angles = np.unwrap(np.arctan2(directions[:, 1], directions[:, 0]))
    density = stress_integrand(inner, u[rings[0]], notch=notch)
    if not notch:
        angles = np.r_[angles, angles[0] + 2 * np.pi]
        density = np.r_[density, density[0]]
    stress = np.sum(np.diff(angles) * (density[:-1] + density[1:]) / 2) / (
        np.pi / 2 if notch else np.pi
    )
    return {
        "n": n,
        "nodes": len(xy),
        "stress_MPa": stress,
        "elapsed_s": perf_counter() - start,
        "peak_rss_bytes": worker_peak_bytes(),
    }


def evaluate(path: Path, route: str, size: float, refinement: float | None = None) -> dict:
    """Solve transverse tension on one imported mesh.

    Returns:
        Stress, geometry, mesh quality and costs.
    """
    xyz, cells, faces, tags, supports, generation = plate.plate_mesh(path, route, size, refinement)
    return solve_mesh(
        xyz,
        cells,
        faces,
        tags,
        supports,
        generation=generation,
        notch_bounds=plate._notch_bounds(path),
    )


def solve_mesh(  # ruff: ignore[too-many-arguments, too-many-locals, too-many-positional-arguments] - The labelled mesh, CAD supports and generation cost describe one measured solve.
    xyz: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    supports: list[gp_Pln | gp_Cylinder],
    generation: float,
    notch_bounds: dict[int, tuple[float, float]] | None,
) -> dict[str, object]:
    """Solve using the labelled exterior in physical plate coordinates.

    Returns:
        Bore stress, boundary distances, mesh quality and solve costs.
    """
    notch = notch_bounds is not None
    errors, reverse, caps = plate._boundary_geometry(
        xyz,
        faces,
        tags,
        supports,
        notch_bounds=notch_bounds,
    )
    start = perf_counter()
    matrix, quality = tet._stiffness(xyz, cells, young=plate.YOUNG, poisson=0)
    assembly = perf_counter() - start
    u = np.zeros_like(xyz)
    fixed = np.zeros_like(xyz, dtype=bool)
    fixed[caps[0], 2] = True
    for tag, support in enumerate(supports, 1):
        boundary = faces[tags == tag]
        if isinstance(support, gp_Cylinder):
            bore = boundary
        elif abs(support.Axis().Direction().X()) > AXIS_ALIGNMENT:
            nodes = np.unique(boundary)
            end = round(support.Location().X())
            require(
                end in {0, LENGTH} and np.max(abs(xyz[nodes, 0] - end)) < END_TOL,
                "End label mismatch",
            )
            fixed[nodes, :2] = True
            u[nodes, 0] = end * 0.001
    free = ~fixed.ravel()
    start = perf_counter()
    u.ravel()[free] = spsolve(matrix[free][:, free], -(matrix @ u.ravel())[free])
    solve = perf_counter() - start
    shape, deriv = tet._shape(tet._TRI_BARY, tet.TRI_EDGES)
    x = xyz[bore]
    jac = np.einsum("fni,qnr->fqri", x - x[:, :1], deriv)
    area = np.linalg.norm(np.cross(jac[:, :, 0], jac[:, :, 1]), axis=-1)
    stress = np.sum(
        area * stress_integrand(shape @ x, shape @ u[bore], notch=notch) * tet._TRI_WEIGHTS / 2,
    ) / (4 * np.pi * plate.RADIUS * (0.5 if notch else 1))
    solid_area = 96 - np.pi * plate.RADIUS**2 / 2 if notch else plate.AREA
    return dict(
        labelled_triangles={int(tag): int(np.sum(tags == tag)) for tag in np.unique(tags)},
        stress_MPa=stress,
        generation_s=generation,
        assembly_s=assembly,
        solve_s=solve,
        cells=len(cells),
        nodes=len(xyz),
        free_dofs=int(free.sum()),
        peak_rss_bytes=worker_peak_bytes(),
        face_sample_errors_mm=errors,
        reverse_face_witness_mm=reverse,
        relative_volume_error=abs(quality["signed_solid_volume_mm3"] / (4 * solid_area) - 1),
        **quality,
    )


def _assess(row: dict, refs: list[dict]) -> None:
    require(
        len(refs) == len(LEVELS) and all("stress_MPa" in v for v in refs),
        "Incomplete reference",
    )
    stresses = np.array([v["stress_MPa"] for v in refs])
    changes = np.abs(np.diff(stresses))
    require(
        changes[-1] < changes[-2] / 2 and changes[-1] / stresses[-1] < REFERENCE_TOL,
        "Reference unconverged",
    )
    error = abs(row["stress_MPa"] / stresses[-1] - 1)
    row["relative_stress_error"] = error
    accepted = (
        error + changes[-1] / stresses[-1] <= STRESS_TOL
        and row["relative_volume_error"] <= plate.RELATIVE_TOL
        and max(
            *row["face_sample_errors_mm"].values(),
            *row["reverse_face_witness_mm"].values(),
        )
        <= plate.DISTANCE_TOL
    )
    row["status"] = "accepted" if accepted else "missed_target"


def main() -> None:  # ruff: ignore[too-many-locals]
    """Run reference refinements and both exchange formats in fresh workers."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--local-refinement", action="store_true")
    parser.add_argument("--fixture", choices=("plate", "notch"), default="plate")
    options = parser.parse_args()
    output = options.output
    result = {"configuration": cad._configuration(), "reference": [], "runs": []}
    result["configuration"]["gmsh_options"].update(
        {**plate.IMPORT_OPTIONS, "Mesh.ElementOrder": 2, "Mesh.Algorithm3D": 1},
    )
    for key in ("gmsh_algorithm_3d", "gmsh_sweep"):
        del result["configuration"][key]
    result["inputs"] = {
        f"{options.fixture}.{ext}": cad._hashes()[f"{options.fixture}.{ext}"]
        for ext in ("step", "iges")
    }
    for script in (Path(__file__), Path(plate.__file__), Path(tet.__file__)):
        result["configuration"]["script_sha256"][script.name] = cad._digest(script)
    cases = [
        (ext, r, h, None, 1)
        for ext in ("step", "iges")
        for r in ("prism", "gmsh", "gmsh-sewn")
        if ext == "iges" or r != "gmsh-sewn"
        for h in ((2.0, 1.4, 1.0) if r == "prism" else (2.0, 1.4, 1.0, 0.8, 0.65))
    ]
    if options.local_refinement:
        cases = [
            (ext, route, size, refinement, repeat)
            for repeat in range(1, 4)
            for ext in ("step", "iges")
            for route in ("gmsh", "prism")
            for size in (2.0, 3.0)
            for refinement in ((0.5, 0.75, 1.0) if route == "gmsh" else (0.008, 0.025, 0.075))
        ]
        cases += [
            (ext, route, size, None, repeat)
            for repeat in range(1, 4)
            for ext in ("step", "iges")
            for route, size in (("gmsh", 0.8), ("prism", 2.0))
        ]
        if options.fixture == "notch":
            cases += [("iges", "gmsh-sewn", 2.0, 0.75, i) for i in range(1, 4)]
    labels = [f"reference {n}" for n in LEVELS] + [
        f"{ext} {r} {h} {refinement} run {repeat}" for ext, r, h, refinement, repeat in cases
    ]
    with Job(parts=labels) as job:
        for index, label in enumerate(labels):
            with job.part(label) as part:
                part.update(0, label, case=index + 1, total=len(labels), force=True)
                start = perf_counter()
                ref = index < len(LEVELS)
                if ref:
                    row = {"n": LEVELS[index]}
                    function, args = reference, (row["n"], options.fixture)
                else:
                    ext, route, size, refinement, repeat = cases[index - len(LEVELS)]
                    row = {"format": ext, "route": route, "size_mm": size}
                    if options.local_refinement:
                        key = "bore_size_mm" if route.startswith("gmsh") else "chord_tolerance_mm"
                        row.update({key: refinement, "repeat": repeat})
                    function = evaluate
                    args = (cad.FIXTURES / f"{options.fixture}.{ext}", route, size, refinement)
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row.update(pool.apply_async(function, args).get(240))
                    if not ref:
                        _assess(row, result["reference"])
                except Exception as exc:  # ruff: ignore[blind-except] - retain failed cases.
                    row.update(status="failed", reason=f"{type(exc).__name__}: {exc}")
                row["elapsed_with_worker_s"] = perf_counter() - start
                result["reference" if ref else "runs"].append(row)
                output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            job.result(label, completed=1)


if __name__ == "__main__":
    main()
