# Copyright (c) 2026 Kevin Marchais
"""Fedoo Tet4 convergence at the edges of a notched plate in bending."""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - Isolate solver measurements in fresh interpreters.
import sys
import tempfile
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING

import cad_notch_edge_fields as fields
import cad_notch_transfer as transfer
import fedoo as fd
import numpy as np
from fedoo_convergence import _audit_free_equations  # ruff: ignore[import-private-name] - Verify the free Fedoo equilibrium equations.
from pueue_progress import Job
from scipy.spatial import cKDTree

from benchmarks.cad.metrics import triangle_quality
from demos.solver.cad_tube_quadratic import _TRI_BARY, _TRI_WEIGHTS  # ruff: ignore[import-private-name] - Use the same surface quadrature as the reference solver.

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from meshers import Mesh
    from OCP.gp import gp_Cylinder, gp_Pln

LEVELS = {
    # Cap spacing and a sag that scales with h² so the circular chords also refine.
    "lattice-prism": [(h, 0.0045 * (h / 0.39) ** 2) for h in (0.78, 0.55, 0.39, 0.28, 0.20)],
    "lattice-fine-rim": [(h, 0.001125 * (h / 0.39) ** 2) for h in (0.78, 0.55, 0.39, 0.28, 0.20)],
    "gmsh-hxt": [(h, 0) for h in (0.62, 0.44, 0.31, 0.22, 0.16)],
    "gmsh-field-hxt": [(h, 0.6 * h) for h in (0.60, 0.425, 0.30, 0.215, 0.155)],
}
TRIANGLE_CORNERS = 3
OWNER_TOL = 1e-10
RIM_OUTER_RADIUS = 1.9
STRAIGHT_BAND_Y = 7.6
STRAIGHT_BAND_END_X = 11
HEX_LEVELS = (7, 9, 13, 17)


def feature_edges(
    points: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    supports: list[gp_Pln | gp_Cylinder],
) -> dict:
    """Recover CAD edges from neighboring solver-read face IDs.

    Returns:
        Edge distances to supporting surfaces and incident triangle quality.
    """
    # Recover physical CAD edges from the two solver-read face IDs at each edge.
    edges = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    order = np.lexsort(edges.T)
    pairs = order.reshape(-1, 2)
    np.testing.assert_array_equal(edges[pairs[:, 0]], edges[pairs[:, 1]])
    owners = pairs // 3
    different = tags[owners[:, 0]] != tags[owners[:, 1]]
    nodes = edges[pairs[different, 0]]
    facepair = tags[owners[different]]
    xyz = points[nodes]
    test_points = np.concatenate((xyz, xyz.mean(axis=1, keepdims=True)), axis=1)
    squared = np.zeros(test_points.shape[:2])
    for tag, support in enumerate(supports, 1):
        ids = np.any(facepair == tag, axis=1)
        if isinstance(support, transfer.stress.gp_Cylinder):
            error = np.linalg.norm(test_points[ids, :, :2] - [4, 0], axis=2) - 1.5
        else:
            error = (
                test_points[ids] - support.Location().Coord()
            ) @ support.Axis().Direction().Coord()
        squared[ids] += error**2
    quality = triangle_quality(points[faces])
    touches = np.isin(faces, nodes).any(axis=1)
    return {
        "feature_segments": len(nodes),
        "feature_tag_pairs": len(np.unique(np.sort(facepair, axis=1), axis=0)),
        "edge_vertex_max_mm": np.sqrt(squared[:, :2].max()),
        "edge_midpoint_max_mm": np.sqrt(squared[:, 2].max()),
        "edge_incident_triangles": int(touches.sum()),
        "triangle_min_p05_median": np.quantile(quality, [0, 0.05, 0.5]).tolist(),
        "edge_triangle_min_p05_median": np.quantile(quality[touches], [0, 0.05, 0.5]).tolist(),
        "away_triangle_min_p05_median": np.quantile(quality[~touches], [0, 0.05, 0.5]).tolist(),
    }


def _rim_quality(  # ruff: ignore[too-many-arguments] - mesh and derived Tet4 quality.
    points: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    supports: list,
    *,
    tet_quality: np.ndarray,
    require_cad: bool = True,
) -> dict:
    (wall,) = [
        tag
        for tag, support in enumerate(supports, 1)
        if isinstance(support, transfer.stress.gp_Cylinder)
    ]
    caps = [
        tag
        for tag, support in enumerate(supports, 1)
        if tag != wall and np.isclose(abs(support.Axis().Direction().Z()), 1)
    ]
    rim = np.intersect1d(faces[tags == wall], faces[np.isin(tags, caps)])
    radial = np.hypot(points[rim, 0] - 4, points[rim, 1])
    if require_cad:
        np.testing.assert_allclose(radial, 1.5, atol=1e-8, rtol=0)
    on_rim = np.zeros(len(points), dtype=bool)
    on_rim[rim] = True
    tet = tet_quality[on_rim[cells].any(axis=1)]
    tri = faces[on_rim[faces].any(axis=1)]
    return {
        "rim_nodes": len(rim),
        "rim_on_cad": bool(np.allclose(radial, 1.5, atol=1e-8, rtol=0)),
        "rim_vertex_error_mm": float(np.max(np.abs(radial - 1.5))),
        "rim_tet4": len(tet),
        "rim_tri3": len(tri),
        "rim_tet_min_p05_median": np.quantile(tet, [0, 0.05, 0.5]).tolist(),
        "rim_triangle_min_p05_median": np.quantile(
            triangle_quality(points[tri]),
            [0, 0.05, 0.5],
        ).tolist(),
    }


def _fedoo(  # ruff: ignore[too-many-locals, too-many-arguments] - Export optional reactions from the same timed problem without changing the existing solver return type.
    points: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    supports: list[gp_Pln | gp_Cylinder],
    *,
    reactions: list | None = None,
) -> tuple[np.ndarray, np.ndarray, dict]:
    start = perf_counter()
    fd.ModelingSpace("3D")
    mesh = fd.Mesh(points.copy(), cells.copy(), "tet4")
    weak = fd.weakform.StressEquilibrium(fd.constitutivelaw.ElasticIsotrop(1000, 0))
    assembly = fd.Assembly.create(weak, mesh, n_elm_gp=1)
    problem = fd.problem.Linear(assembly)
    ends = {}
    for tag, support in enumerate(supports, 1):
        if (
            isinstance(support, transfer.stress.gp_Cylinder)
            or abs(support.Axis().Direction().X()) < fields.bending.AXIAL_ALIGNMENT
        ):
            continue
        x = round(support.Location().X())
        nodes = np.unique(faces[tags == tag])
        np.testing.assert_allclose(points[nodes, 0], x, atol=1e-8)
        ends[x] = nodes
        values = np.zeros((len(nodes), 3))
        if x == fields.bending.LENGTH_MM:
            values[:, 0] = 0.003 * (points[nodes, 2] - 2)
        for i, component in enumerate(("DispX", "DispY", "DispZ")):
            problem.bc.add("Dirichlet", nodes, component, values[:, i])
    np.testing.assert_equal(sorted(ends), [0, fields.bending.LENGTH_MM])
    iterations = 0

    def count(_: np.ndarray) -> None:
        nonlocal iterations
        iterations += 1

    problem.set_solver("cg", precond=True, rtol=1e-10, atol=0, maxiter=10000, callback=count)
    assembly.get_global_matrix()
    assembled = perf_counter()
    problem.solve()
    solved = perf_counter()
    u = problem.get_disp().T
    fixed = np.r_[ends[0], ends[12]]
    prescribed = np.zeros_like(u[fixed])
    prescribed[len(ends[0]) :, 0] = 0.003 * (points[ends[12], 2] - 2)
    np.testing.assert_allclose(u[fixed], prescribed, atol=1e-12, rtol=0)
    free, residual = _audit_free_equations(problem, u, fixed)
    if residual > fields.bending.RESIDUAL_LIMIT:
        message = f"Reduced equilibrium residual {residual}"
        raise ValueError(message)
    sigma = assembly.sv["Stress"].to_tensor().transpose(2, 0, 1)
    matrix = problem.get_A()
    internal = matrix @ u.T.ravel()
    energy = float(u.T.ravel() @ internal / 2)
    if reactions is not None:
        # All loading in this study is prescribed displacement.
        reactions.extend(
            zip(fixed.tolist(), internal.reshape(3, -1).T[fixed].tolist(), strict=True),
        )
    return (
        u,
        sigma,
        {
            "energy_Nmm": energy,
            "free_dofs": free,
            "cg_iterations": iterations,
            "residual": residual,
            "assembly_s": assembled - start,
            "solve_s": solved - assembled,
        },
    )


def _tet_solution_at(  # ruff: ignore[too-many-locals] - Reuse the owner search inverses for gradients and interpolation.
    points: np.ndarray,
    cells: np.ndarray,
    u: np.ndarray,
    xyz: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Interpolate Tet4 displacements at common physical probes.

    Returns:
        Displacement vectors, their gradients, and the owning tetrahedron indices.

    Raises:
        ValueError: A probe lies outside the mesh.
    """
    vertices = points[cells]
    inverse = np.linalg.inv((vertices[:, 1:] - vertices[:, :1]).transpose(0, 2, 1))
    tree = cKDTree(vertices.mean(axis=1))
    owners = np.full(len(xyz), -1)
    for count in (8, 32, 128, 512):
        missing = np.flatnonzero(owners < 0)
        if not len(missing):
            break
        candidates = tree.query(xyz[missing], k=min(len(cells), count))[1].reshape(len(missing), -1)
        delta = xyz[missing, None] - vertices[candidates, 0]
        weights = np.einsum("nkij,nkj->nki", inverse[candidates], delta)
        lower = np.minimum(weights.min(axis=2), 1 - weights.sum(axis=2))
        best = lower.argmax(axis=1)
        valid = lower[np.arange(len(best)), best] >= -OWNER_TOL
        owners[missing[valid]] = candidates[np.flatnonzero(valid), best[valid]]
    if (owners < 0).any():
        message = f"{(owners < 0).sum()} common probes outside the Tet4s"
        raise ValueError(message)
    ids = cells[owners]
    p = vertices[owners]
    inverse = inverse[owners]
    local = np.einsum("nij,nj->ni", inverse, xyz - p[:, 0])
    shape = np.column_stack((1 - local.sum(axis=1), local))
    np.testing.assert_array_less(-2e-7, np.min(shape))
    np.testing.assert_allclose(np.einsum("ni,nij->nj", shape, p), xyz, atol=1e-10, rtol=0)
    nodal = u[ids]
    gradient = (nodal[:, 1:] - nodal[:, :1]).transpose(0, 2, 1) @ inverse
    return np.einsum("ni,nij->nj", shape, nodal), gradient, owners


def _sample_tet(
    points: np.ndarray,
    cells: np.ndarray,
    u: np.ndarray,
    sigma: np.ndarray,
    xyz: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    values, gradient, owners = _tet_solution_at(points, cells, u, xyz)
    # Compare Fedoo's raw Gauss-point stresses with an independent displacement gradient.
    np.testing.assert_allclose(sigma[owners], fields.stress(gradient), rtol=1e-9, atol=1e-10)
    return values, sigma[owners]


def field_errors(
    u: np.ndarray,
    sigma: np.ndarray,
    reference: dict[str, np.ndarray],
    groups: np.ndarray,
) -> dict:
    """Compare sampled displacement and stress in each material region.

    Returns:
        Relative field errors indexed by region name.
    """
    regions = {}
    for i, region in enumerate(fields.REGIONS):
        ids = np.flatnonzero(groups == i)
        diff = sigma[ids] - reference["sigma"][ids]
        scale = np.linalg.norm(reference["sigma"][ids]) / np.sqrt(len(ids))
        error = fields.relative_rms(sigma[ids], reference["sigma"][ids])
        half = ids[: len(ids) // 2]
        regions[region] = {
            "samples": len(ids),
            "displacement_rms_error": fields.relative_rms(u[ids], reference["u"][ids]),
            "stress_rms_error": error,
            "stress_error_p95_over_reference_rms": np.quantile(
                np.linalg.norm(diff, axis=(1, 2)),
                0.95,
            )
            / scale,
            "half_sample_stress_rms_error": fields.relative_rms(
                sigma[half],
                reference["sigma"][half],
            ),
        }
    return regions


def crown_stress(xyz: np.ndarray, sigma: np.ndarray, groups: np.ndarray) -> float:
    """Average signed hoop stress over probes near the notch crown.

    Returns:
        Bending hoop stress in MPa.
    """
    radial = xyz[:, :2] - [4, 0]
    theta = np.arctan2(radial[:, 1], radial[:, 0])
    crown = (groups == 1) & (theta >= np.pi / 3) & (theta <= 2 * np.pi / 3)
    tangent = np.column_stack((-np.sin(theta[crown]), np.cos(theta[crown]), np.zeros(crown.sum())))
    hoop = np.einsum("ni,nij,nj->n", tangent, sigma[crown], tangent)
    return float(np.mean(np.sign(xyz[crown, 2] - 2) * hoop))


def cap_traction(  # ruff: ignore[too-many-arguments, too-many-locals, too-many-positional-arguments] - Integrate both edge bands over the tagged mesh and its element stresses.
    points: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    supports: list[gp_Pln | gp_Cylinder],
    sigma: np.ndarray,
) -> dict:
    """Integrate residual traction on the two unloaded caps.

    Returns:
        RMS traction in MPa and sampled cap area for each edge band.
    """
    numerators = np.zeros(2)
    areas = np.zeros(2)
    n_caps = 0
    for tag, support in enumerate(supports, 1):
        if (
            isinstance(support, transfer.stress.gp_Cylinder)
            or abs(support.Axis().Direction().Z()) < fields.bending.AXIAL_ALIGNMENT
        ):
            continue
        n_caps += 1
        skin = np.sort(faces[tags == tag], axis=1)
        on_cap = np.isin(cells, np.unique(skin))
        owners = np.flatnonzero(on_cap.sum(axis=1) == TRIANGLE_CORNERS)
        triangles = np.sort(cells[owners][on_cap[owners]].reshape(-1, 3), axis=1)
        np.testing.assert_array_equal(triangles[np.lexsort(triangles.T)], skin[np.lexsort(skin.T)])
        p = points[triangles]
        area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2
        x, y, _ = np.moveaxis(_TRI_BARY @ p, -1, 0)
        radius = np.hypot(x - 4, y)
        weights = area[:, None] * _TRI_WEIGHTS
        normal = support.Axis().Direction().Coord()
        traction_sq = np.sum((sigma[owners] @ normal) ** 2, axis=1)
        for i, mask in enumerate((
            (radius >= fields.MIN_PROBE_RADIUS) & (radius <= RIM_OUTER_RADIUS),
            (y >= STRAIGHT_BAND_Y) & (x >= 1) & (x <= STRAIGHT_BAND_END_X),
        )):
            band_area = (weights * mask).sum(axis=1)
            areas[i] += band_area.sum()
            numerators[i] += band_area @ traction_sq
    np.testing.assert_equal(n_caps, 2)
    np.testing.assert_array_less(0, areas)
    return {
        region: {"rms_MPa": rms, "sampled_area_mm2": area}
        for region, rms, area in zip(
            ("notch rim", "straight cap edge"),
            np.sqrt(numerators / areas),
            areas,
            strict=True,
        )
    }


def trial(  # ruff: ignore[too-many-arguments, too-many-positional-arguments] - pinned geometry, sizing, and reference.
    shape: str,
    ext: str,
    route: str,
    level: int | None,
    holdout: Path,
    folder: Path,
    *,
    sizing: tuple[float, float] | None = None,
    extent_mm: float = 3,
    rim_growth: float | None = None,
    reference_levels: Sequence[int] = HEX_LEVELS[-2:],
    edit: Callable[[Mesh, list], Mesh] | None = None,
) -> dict:
    """Compare a Fedoo Tet4 solution with curved hexahedral reference fields.

    Returns:
        Mesh, field, geometry, algebraic residual, and timing measurements.

    Raises:
        ValueError: Neither explicit sizing nor a refinement level was supplied.
    """
    if sizing is None:
        if level is None:
            message = "A refinement level or explicit sizing is required"
            raise ValueError(message)
        h, wall = LEVELS[route][level]
    else:
        h, wall = sizing
    previous_n, current_n = reference_levels
    reference = dict(np.load(folder / f"ref-{current_n}.npz"))
    previous = dict(np.load(folder / f"ref-{previous_n}.npz"))
    xyz, groups = fields.probes()

    def solve(  # ruff: ignore[too-many-arguments, too-many-locals, too-many-positional-arguments] - Transfer solver callback samples both reference fields on the same mesh.
        points: np.ndarray,
        cells: np.ndarray,
        faces: np.ndarray,
        tags: np.ndarray,
        supports: list[gp_Pln | gp_Cylinder],
        generation: float,
        bounds: dict[int, tuple[float, float]] | None,
    ) -> dict:
        u, sigma, row = _fedoo(points, cells, faces, tags, supports)
        sample_u, sample_sigma = _sample_tet(points, cells, u, sigma, xyz)
        forward, reverse, _ = transfer.plate._boundary_geometry(  # ruff: ignore[private-member-access] - Use the plate study's tagged boundary audit.
            points,
            faces,
            tags,
            supports,
            notch_bounds=bounds,
        )
        p = points[cells]
        volume = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
        if volume.min() <= 0:
            message = "Nonpositive signed Tet4 volume"
            raise ValueError(message)
        (tag,) = [
            i
            for i, support in enumerate(supports, 1)
            if isinstance(support, transfer.stress.gp_Cylinder)
        ]
        wall_faces = faces[tags == tag]
        x = points[wall_faces]
        weights = _TRI_WEIGHTS
        area = np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1) / 2
        bary = _TRI_BARY
        hoop = fields.bending.bending_stress(
            bary @ x,
            bary @ u[wall_faces],
            area[:, None] * weights,
        )
        if sizing is not None:
            row["array_sha256"] = {
                name: hashlib.sha256(np.ascontiguousarray(array)).hexdigest()
                for name, array in (
                    ("points", points),
                    ("cells", cells),
                    ("faces", faces),
                    ("tags", tags),
                )
            }
            edges = transfer.stress.tet.TET_EDGES
            squared = sum(np.sum((p[:, a] - p[:, b]) ** 2, axis=1) for a, b in edges)
            quality = 72 * np.sqrt(3) * volume / squared**1.5
            row["tet_min_p05_median"] = np.quantile(quality, [0, 0.05, 0.5]).tolist()
            # Retain off-CAD experimental controls in the report as failed cases.
            row.update(
                _rim_quality(
                    points,
                    cells,
                    faces,
                    tags,
                    supports,
                    tet_quality=quality,
                    require_cad=edit is None,
                ),
            )
        return dict(
            **row,
            cells=len(cells),
            nodes=len(points),
            faces=len(faces),
            generation_s=generation,
            peak_bytes=transfer.stress.worker_peak_bytes(),
            volume_mm3=volume.sum(),
            min_cell_volume_mm3=volume.min(),
            forward_mm=max(forward.values()),
            reverse_mm=max(reverse.values()),
            crown_MPa=crown_stress(xyz, sample_sigma, groups),
            hoop_MPa=hoop,
            regions=field_errors(sample_u, sample_sigma, reference, groups),
            free_cap_traction=cap_traction(points, cells, faces, tags, supports, sigma),
            stress_rms_vs_previous={
                region: fields.relative_rms(
                    sample_sigma[groups == i],
                    previous["sigma"][groups == i],
                )
                for i, region in enumerate(fields.REGIONS)
            },
            **feature_edges(points, faces, tags, supports),
        )

    method = "lattice-prism" if route == "lattice-fine-rim" else route
    return transfer.measure(
        shape,
        ext,
        0,
        holdout,
        settings=[(method, h, wall)],
        solve=solve,
        extent_mm=extent_mm,
        order=1,
        rim_growth=rim_growth,
        edit=edit,
    )


def run_worker(arguments: Sequence[str | int | Path], output: Path) -> dict:
    """Run one reference or Tet4 case in a fresh interpreter.

    Returns:
        Measurements read from the worker JSON file.

    Raises:
        RuntimeError: The worker exited with an error.
    """
    result = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - Run this script with the current interpreter and an argument vector.
        [sys.executable, __file__, *map(str, arguments), str(output)],
        check=False,
        capture_output=True,
        text=True,
        timeout=1200,
    )
    if result.returncode:
        raise RuntimeError(result.stderr.strip().splitlines()[-1])
    return json.loads(output.read_text(encoding="utf-8"))


def reference_report(folder: Path, levels: Sequence[int] = HEX_LEVELS) -> list[dict]:
    """Read each reference level and compare consecutive probe fields.

    Returns:
        Ordered reference measurements and field changes.
    """
    xyz, groups = fields.probes()
    rows = []
    previous = None
    for level in levels:
        ref = dict(np.load(folder / f"ref-{level}.npz"))
        row = json.loads((folder / f"ref-{level}.json").read_text())
        row["crown_MPa"] = crown_stress(xyz, ref["sigma"], groups)
        if previous is not None:
            row["previous_level_change"] = field_errors(
                previous["u"],
                previous["sigma"],
                ref,
                groups,
            )
        rows.append(row)
        previous = ref
    return rows


def _report_result(job: Job, name: str, row: dict, reference: dict) -> None:
    row["energy_error"] = abs(row["energy_Nmm"] / reference["energy_Nmm"] - 1)
    row["crown_error"] = abs(row["crown_MPa"] / reference["crown_MPa"] - 1)
    row["wall_moment_error"] = abs(row["hoop_MPa"] / reference["hoop_MPa"] - 1)
    job.result(
        name,
        cells=row["cells"],
        rim_error=row["regions"]["notch rim"]["stress_rms_error"],
    )


def compare(folder: Path, holdout: Path, output: Path) -> None:
    """Run the Fedoo refinement cases and save each result as it finishes."""
    cases = [
        (shape, ext, route, level)
        for shape, ext in (("release", "iges"), ("holdout", "step"))
        for route in LEVELS
        for level in range(len(LEVELS[route]))
    ]
    refs = reference_report(folder)
    data = {
        "reference": refs,
        "levels": LEVELS,
        "configuration": transfer.cad._configuration(),  # ruff: ignore[private-member-access] - Record the common CAD benchmark configuration.
        "fedoo": importlib.metadata.version("fedoo"),
        "simcoon": importlib.metadata.version("simcoon"),
        "scikit_fem": importlib.metadata.version("scikit-fem"),
        "runs": [],
    }
    config = data["configuration"]
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config["gmsh_options"].update(transfer.plate.IMPORT_OPTIONS)
    names = [f"{shape}/{route}/{level}" for shape, _, route, level in cases]
    with Job(parts=names) as job, tempfile.TemporaryDirectory() as temp:
        for name, (shape, ext, route, level) in zip(names, cases, strict=True):
            row = {"shape": shape, "format": ext, "route": route, "level": level}
            try:
                with job.part(name) as part:
                    part.update(0, f"Solve {name}", spacing=LEVELS[route][level][0], force=True)
                    row.update(
                        run_worker(
                            ("worker", folder, holdout, shape, ext, route, level),
                            Path(temp) / "case.json",
                        ),
                    )
                    part.update(1, "Sampled raw element stresses", cells=row["cells"], force=True)
                _report_result(job, name, row, refs[-1])
            except (RuntimeError, subprocess.TimeoutExpired) as e:
                row["error"] = str(e)
            data["runs"].append(row)
            output.write_text(json.dumps(data, allow_nan=False) + "\n", encoding="utf-8")
        job.update(1, "Fedoo refinement study finished", cases=len(cases), force=True)


def main() -> None:
    """Generate reference fields or compare Fedoo bending solutions."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    ref = commands.add_parser("reference")
    ref.add_argument("folder", type=Path)
    ref.add_argument("--levels", type=int, nargs="+", default=HEX_LEVELS)
    one = commands.add_parser("ref-worker")
    one.add_argument("n", type=int)
    one.add_argument("values", type=Path)
    one.add_argument("output", type=Path)
    batch = commands.add_parser("compare")
    worker = commands.add_parser("worker")
    for command in (batch, worker):
        command.add_argument("folder", type=Path)
        command.add_argument("holdout", type=Path)
    worker.add_argument("shape")
    worker.add_argument("ext")
    worker.add_argument("route", choices=LEVELS)
    worker.add_argument("level", type=int)
    for command in (batch, worker):
        command.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "ref-worker":
        start = perf_counter()
        row = fields.reference_level(args.n, args.values)
        args.output.write_text(json.dumps(dict(**row, wall_s=perf_counter() - start)))
    elif args.command == "reference":
        args.folder.mkdir(exist_ok=True, parents=True)
        names = [f"Hex level {n}" for n in args.levels]
        with Job(parts=names) as job:
            for n, name in zip(args.levels, names, strict=True):
                with job.part(name) as part:
                    part.update(0, name, level=n, force=True)
                    row = run_worker(
                        ("ref-worker", n, args.folder / f"ref-{n}.npz"),
                        args.folder / f"ref-{n}.json",
                    )
                    part.update(1, "Sampled reference field", dofs=row["dofs"], force=True)
                job.result(name, dofs=row["dofs"], energy=row["energy_Nmm"])
            job.update(1, "Reference fields saved", levels=len(args.levels), force=True)
    elif args.command == "worker":
        # Load both mesh-generation backends before the generation clock.
        importlib.import_module("gmsh")
        importlib.import_module("meshers")
        args.output.write_text(
            json.dumps(
                trial(args.shape, args.ext, args.route, args.level, args.holdout, args.folder),
                allow_nan=False,
            ),
        )
    else:
        compare(args.folder, args.holdout, args.output)


if __name__ == "__main__":
    main()
