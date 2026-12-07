# Copyright (c) 2026 Kevin Marchais
"""Compare straight-sided tetrahedra on a non-exact manufactured elasticity field."""

# ruff: file-ignore[import-private-name] - Reuse the benchmark CAD import, partition controls and Tet10 energy operator.
import argparse
import json
import multiprocessing
import warnings
from collections.abc import Callable
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from types import ModuleType

import gmsh
import meshers
import numpy as np
from cad_t20 import CASE, TARGET, MeshArrays, red_refine, reference_energy
from cad_tube_frame import FRAME, OFFSET, ORIGIN
from convergence import ElementQuadrature, _solve_dirichlet
from meshers import _meshers
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopAbs import TopAbs_FACE
from pueue_progress import Job
from scipy.optimize import OptimizeWarning
from scipy.spatial.transform import Rotation
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

from demos.solver import cad_tube_quadratic as tet
from demos.solver.solver_checks import require
from tools.cad_benchmark import (
    FIXTURES,
    OPTIONS,
    _configuration,
    _digest,
    _gmsh_arrays,
    _hashes,
    _sew_frustum,
)
from tools.cad_corpus import MODELS, _audit, _inspect, _wheel_files
from tools.cad_fan_quality import diagnose
from tools.cad_partition import FAN, _bore, _face_adjacency, _generate
from tools.cad_reference.exchange import _read_shape, index_shapes
from tools.cad_tetrahedron import worker_peak_bytes

CENTROID_TOL_MM = 1e-4
AREA_TOL_MM2 = 1e-3
SEAM_TOL_MM = 1e-6
S = 1e-4  # mm^-2


def field(points: np.ndarray, *, affine: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return the cubic displacement, its gradient and the balancing body force."""
    del affine  # Both quadrature modes use the cubic manufactured field.
    x = points[..., 0]
    u = np.zeros_like(points)
    grad = np.zeros((*points.shape, 3))
    force = np.zeros_like(points)
    u[..., 0] = S * x**3
    grad[..., 0, 0] = 3 * S * x**2
    force[..., 0] = -18 * S * x
    return u, grad, force


def integrals(  # ruff: ignore[too-many-locals] - Batched Keast integration also computes the independent fourth moment.
    mesh: meshers.Mesh,
    displacement: np.ndarray | None = None,
) -> np.ndarray | dict[str, float]:
    """Integrate load or energy on affine cells with the degree-five Keast rule.

    Returns:
        The assembled nodal load, or the energy norms and relative error for a displacement.
    """
    cells = mesh.tetrahedra
    bary, weights = tet._TET_BARY, tet._TET_WEIGHTS  # ruff: ignore[private-member-access] - Reuse the benchmark CAD import, partition controls and Tet10 energy operator.
    basis = bary
    deriv = np.broadcast_to(np.vstack((-np.ones(3), np.eye(3))), (len(bary), 4, 3))
    if cells.shape[1] == tet.TET_NODES:
        basis, deriv = tet._shape(bary, tet.TET_EDGES)  # ruff: ignore[private-member-access] - Reuse the benchmark CAD import, partition controls and Tet10 energy operator.
    rhs = np.zeros_like(mesh.points)
    exact = error = moment = 0.0
    for start in range(0, len(cells), 512):
        batch = cells[start : start + 512]
        corners = mesh.points[batch[:, :4]]
        jac = (corners[:, 1:] - corners[:, :1]).transpose(0, 2, 1)
        volume = np.linalg.det(jac) / 6
        x = corners[:, :, 0] @ bary.T
        if displacement is None:
            np.add.at(rhs[:, 0], batch, (-18 * S * x * weights) @ basis * volume[:, None])
            continue
        grad = deriv @ np.linalg.inv(jac)[:, None]
        delta = np.einsum("tna,tqnb->tqab", displacement[batch], grad)
        delta[:, :, 0, 0] -= 3 * S * x**2
        strain = (delta + delta.swapaxes(-1, -2)) / 2
        density = 2 * (strain**2).sum(axis=(-1, -2)) + strain.trace(axis1=-1, axis2=-2) ** 2
        error += volume @ (density @ weights)
        exact += volume @ ((27 * S**2 * x**4) @ weights)
        # Uniform tetrahedral barycentric moments give mean(x^4) = h4 / 35.
        h = np.zeros((len(batch), 5))
        h[:, 0] = 1
        for vertex in corners[:, :, 0].T:
            for degree in range(1, 5):
                h[:, degree] += vertex * h[:, degree - 1]
        moment += 27 * S**2 * (volume @ h[:, 4]) / 35
    if displacement is None:
        return rhs.ravel()
    np.testing.assert_allclose(exact, moment, rtol=2e-12, atol=0)
    return {
        "relative_energy_error": float(np.sqrt(error / moment)),
        "exact_energy_norm": float(np.sqrt(moment)),
        "quadrature_norm": float(np.sqrt(exact)),
    }


IGES = {
    "t20.iges": "883ecdb6a9cdbe6d2f383cce27ae65725e8fe72e6ce33a06a3f6a27216a72c9b",
    "t20-solid.iges": "70cdfe5f18d1b1e82c3c57f31898c1d16403d9d91cb71083c38792042bd21249",
}


def signatures(path: Path) -> np.ndarray:
    """Return each CAD face centroid and area in import order."""
    rows = []
    for face in index_shapes(_read_shape(path), TopAbs_FACE):
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face, props, 1e-9)
        rows.append([*props.CentreOfMass().Coord(), props.Mass()])
    return np.array(rows)


def correspondence(path: Path, reference: Path) -> dict[str, object]:
    """Return the unique face mapping and largest centroid and area differences."""
    delta = signatures(path)[:, None] - signatures(reference)
    distances = np.linalg.norm(delta[:, :, :3], axis=2)
    matches = (distances < CENTROID_TOL_MM) & (abs(delta[:, :, 3]) < AREA_TOL_MM2)
    require(
        matches.shape == (21, 21) and (matches.sum(0) == 1).all() and (matches.sum(1) == 1).all(),
        "Expected unique STEP face area and centroid matches",
    )
    return {
        "iges_to_step": (matches.argmax(1) + 1).tolist(),
        "max_centroid_delta_mm": float(distances[matches].max()),
        "max_area_delta_mm2": float(abs(delta[:, :, 3][matches]).max()),
    }


def _audit_frame(
    geometry: dict,
    path: Path,
    case: str,
    cad: dict,
    arrays: MeshArrays,
) -> None:
    xyz, _, faces, tags = arrays
    geometry["face_adjacency"] = _face_adjacency(path, faces[:, :3], tags)
    if not geometry["face_adjacency"]["match"]:
        geometry["status"] = "face_adjacency_mismatch"
    if "tube" in case:
        tilted = case.startswith("tilted")
        local = (xyz - ORIGIN) @ FRAME if tilted else xyz
        geometry["bore"] = _bore(
            path,
            np.array([[-5, -5, 0], [5, 5, 4]]),
            2,
            local,
            faces[:, :3],
            (ORIGIN, FRAME) if tilted else None,
        )
        bore = geometry["bore"]
        if abs(bore["mesh_clearance_mm"] - bore["occ_clearance_mm"]) > 0.01 * cad["max_extent_mm"]:
            geometry["status"] = "bore_mismatch"
        # Inspect the union of boundary edges lying on each cylindrical seam.
        triangles = local[faces[:, :3]]
        seams = []
        for radius, angle in ((5, 0), (3, OFFSET if tilted else 0)):
            xy = radius * np.array([np.cos(angle), np.sin(angle)])
            on = np.linalg.norm(triangles[:, :, :2] - xy, axis=2) < SEAM_TOL_MM
            spans = []
            for i in range(3):
                j = (i + 1) % 3
                spans.extend(np.sort(triangles[on[:, i] & on[:, j]][:, [i, j], 2], axis=1))
            end = 0.0
            for lo, hi in sorted(map(tuple, spans)):
                if lo > end + SEAM_TOL_MM:
                    break
                end = max(end, hi)
            seams.append(float(end))
        geometry["seam_contiguous_lengths_mm"] = seams
        if min(seams) < 4 - SEAM_TOL_MM:
            geometry["status"] = "incomplete_seam"


def _check_export(mesh: meshers.Mesh, faces: np.ndarray, tags: np.ndarray) -> None:
    with TemporaryDirectory() as folder:
        out = Path(folder) / "skin.vtkhdf"
        mesh.write_vtkhdf(out, surface=True)
        reader = vtkHDFReader()
        reader.SetFileName(str(out))
        reader.Update()
        grid = reader.GetOutput()
        np.testing.assert_array_equal(
            vtk_to_numpy(grid.GetCells().GetConnectivityArray()),
            faces.ravel(),
        )
        np.testing.assert_array_equal(
            vtk_to_numpy(grid.GetCellData().GetArray("BoundaryTag")),
            tags,
        )


def _gmsh10(  # ruff: ignore[too-many-arguments] - Sizing, sewing and rigid placement are independent Gmsh trial controls.
    path: Path,
    size: float,
    repair: dict,
    *,
    straight: bool,
    sew: bool,
    chord_tolerance: float | None,
    points_per_circle: int | None,
    gmsh_prepare: Callable[[ModuleType], None] | None,
) -> MeshArrays:
    def prepare(model: ModuleType) -> None:
        if points_per_circle:
            model.option.setNumber("Mesh.MeshSizeMin", 0)
            model.option.setNumber("Mesh.MeshSizeFromCurvature", points_per_circle)
            return
        if straight:
            volumes = model.model.getEntities(3)
            rotation = Rotation.from_matrix(FRAME.T).as_rotvec()
            angle = np.linalg.norm(rotation)
            model.model.occ.translate(volumes, *-ORIGIN)
            model.model.occ.rotate(volumes, 0, 0, 0, *(rotation / angle), angle)
        else:
            _sew_frustum(model, repair)
        model.model.occ.synchronize()

    xyz, cells, faces, tags = tet.gmsh_quadratic(
        path,
        size,
        import_options={"Mesh.SecondOrderLinear": 1},
        chord_tolerance=chord_tolerance,
        prepare=gmsh_prepare or (prepare if points_per_circle or sew or straight else None),
    )
    if straight:
        xyz = xyz @ FRAME.T + ORIGIN
    if "repaired_to_original" in repair:
        tags = np.array([repair["repaired_to_original"][int(t)] for t in tags])
    return xyz, cells, faces, tags


def _elevate(arrays: MeshArrays) -> MeshArrays:
    xyz, cells, faces, tags = arrays
    topo = _meshers.edge_nodes(len(xyz), cells, faces)
    return (
        np.vstack((xyz, xyz[topo["edges"]].mean(axis=1))),
        topo["tetrahedra"],
        topo["surface"],
        tags,
    )


def _audit_mesh(
    arrays: MeshArrays,
    reference: Path,
    cad: dict,
    *,
    quadratic: bool,
) -> tuple[np.ndarray, np.ndarray, dict]:
    xyz, cells, faces, tags = arrays
    if quadratic:
        np.testing.assert_allclose(
            xyz[cells[:, 4:]],
            xyz[cells[:, tet.TET_EDGES]].mean(axis=2),
            rtol=0,
            atol=1e-11,
        )
        faces, tags = tet.quadratic_exterior(xyz, cells, faces, tags)
    used = np.unique(cells[:, :4])
    geometry = _audit(
        reference,
        cad,
        (xyz[used], used.searchsorted(cells[:, :4]), used.searchsorted(faces[:, :3]), tags),
    )
    return faces, tags, geometry


def _case_paths(case: str) -> tuple[Path, Path, str]:
    reference = _wheel_files()[0][CASE] if case == CASE or case in IGES else FIXTURES / case
    path = FIXTURES.parent / "partition" / case if case in IGES else reference
    digest = _digest(path)
    require(
        digest == IGES.get(case, MODELS.get(case, _hashes().get(case))),
        "Unexpected CAD digest",
    )
    if case in IGES:
        require(_digest(reference) == MODELS[CASE], "Unexpected reference digest")
    return reference, path, digest


def _original_tags(
    tags: np.ndarray,
    repair: dict,
    mapping: dict,
    recovered: Path | None,
) -> np.ndarray:
    if recovered:
        tags = np.array(repair["recovered_to_original"]["iges_to_step"])[tags - 1]
    if mapping:
        require(set(tags) == set(range(1, 22)), "Missing or unexpected IGES face tags")
        tags = np.array(mapping["iges_to_step"])[tags - 1]
    return tags


def evaluate(  # ruff: ignore[too-many-arguments, too-many-locals, too-many-positional-arguments] - Keep independent trial options and timing boundaries for each archived route.
    case: str,
    route: str,
    divisions: int,
    level: int,
    recovered: Path | None = None,
    # Archived multiprocessing replays pass these optional switches positionally.
    centroid_trial: bool = False,  # ruff: ignore[boolean-type-hint-positional-argument, boolean-default-value-positional-argument]
    normal_trial: bool = False,  # ruff: ignore[boolean-type-hint-positional-argument, boolean-default-value-positional-argument]
    flip_trial: bool = False,  # ruff: ignore[boolean-type-hint-positional-argument, boolean-default-value-positional-argument]
    shift_trial: bool = False,  # ruff: ignore[boolean-type-hint-positional-argument, boolean-default-value-positional-argument]
    frame_study: bool = False,  # ruff: ignore[boolean-type-hint-positional-argument, boolean-default-value-positional-argument]
    size_mm: float | None = None,
    chord_tolerance: float | None = None,
    points_per_circle: int | None = None,
    gmsh_prepare: Callable[[ModuleType], None] | None = None,
    geometry_check: Callable[[Path, np.ndarray, np.ndarray, np.ndarray, dict], None] | None = None,
) -> dict[str, object]:
    """Return geometry, solver error and timings for one cubic-field trial."""
    warnings.filterwarnings(
        "ignore",
        message="Unrecognized options detected:.*threads",
        category=OptimizeWarning,
    )
    straight = route.endswith("-straight")
    route = route.removesuffix("-straight")
    placement = (ORIGIN, FRAME.T) if straight else None
    reference, path, digest = _case_paths(case)
    start = perf_counter()
    cad = _inspect(reference)
    center = reference_energy(reference)[0]
    repair = {}
    mapping = correspondence(path, reference) if case in IGES else {}
    if recovered:
        repair = {
            "recovered_to_original": correspondence(recovered, path),
            "reimport": _inspect(recovered),
        }
        path = recovered
    inspected = perf_counter()

    size = size_mm if size_mm is not None else cad["max_extent_mm"] / divisions
    partition = {}
    if route in {"fan10", "frame10", "local10", "radial10", "iterative10", "radial-iterative10"}:
        arrays = _generate(
            path,
            repair.get("reimport", cad),
            divisions,
            cad["max_extent_mm"] / 500,
            partition,
            centroid_trial=centroid_trial,
            normal_trial=normal_trial,
            flip_trial=flip_trial,
            shift_trial=shift_trial,
            frame_trial=route == "frame10",
            placement=placement,
            notch_trial=route == "local10",
            radial_trial=route in {"radial10", "radial-iterative10"},
            iterative_trial=route in {"iterative10", "radial-iterative10"},
        )
        for _ in range(level):
            arrays = red_refine(arrays)
        xyz, cells, faces, tags = _elevate(arrays)
    elif route == "prism10":
        linear = meshers.generate_cad(path, method="prism", size=size, order=1)
        xyz, cells, faces, tags = _elevate((
            linear.points,
            linear.tetrahedra,
            linear.surface,
            linear.boundary_tags,
        ))
    elif route in {"gmsh10", "gmsh10-sewn"}:
        xyz, cells, faces, tags = _gmsh10(
            path,
            size,
            repair,
            straight=straight,
            sew=route == "gmsh10-sewn" or (case == "t20.iges" and not recovered),
            chord_tolerance=chord_tolerance,
            points_per_circle=points_per_circle,
            gmsh_prepare=gmsh_prepare,
        )
    else:
        xyz, cells, faces, tags = _gmsh_arrays(
            gmsh,
            path,
            size,
            "gmsh-delaunay",
            repair=repair if case == "t20.iges" and not recovered else None,
        )
    tags = _original_tags(tags, repair, mapping, recovered)
    generated = perf_counter()
    if route in {"fan10", "radial10", "iterative10", "radial-iterative10"} and level == 0:
        partition["fan_quality"] = diagnose(xyz, cells)
    faces, tags, geometry = _audit_mesh(
        (xyz, cells, faces, tags),
        reference,
        cad,
        quadratic=route != "gmsh4",
    )
    if geometry_check:
        geometry_check(reference, xyz, faces[:, :3], tags, geometry)
    if frame_study:
        _audit_frame(geometry, path, case, cad, (xyz, cells, faces, tags))
    mesh = meshers.Mesh(xyz - center, cells, faces, tags, (), {})
    _check_export(mesh, faces, tags)
    ready = perf_counter()
    if route == "gmsh4":
        matrix, rhs = ElementQuadrature.from_mesh(mesh, affine=False, field=field).assemble()
    else:
        matrix, _ = tet._stiffness(mesh.points, cells, young=2.5, poisson=0.25)  # ruff: ignore[private-member-access] - Reuse the benchmark CAD import, partition controls and Tet10 energy operator.
        rhs = integrals(mesh)
    assembled = perf_counter()
    u, free, iterations, residual = _solve_dirichlet(mesh, matrix, rhs, affine=False, field=field)
    solved = perf_counter()
    result = integrals(mesh, u)
    return dict(
        **result,
        partition=partition,
        correspondence=mapping,
        repair=repair,
        generation_seconds=generated - inspected,
        status="accepted"
        if geometry["status"] == "ok" and result["relative_energy_error"] <= TARGET
        else "missed_target",
        geometry=geometry,
        sha256=digest,
        centroid_mm=center,
        nodes=len(xyz),
        tetrahedra=len(cells),
        free_dofs=free,
        cg_iterations=iterations,
        relative_residual=residual,
        verified_faces_per_tag={int(t): int(sum(tags == t)) for t in np.unique(tags)},
        inspection_and_generation_seconds=generated - start,
        audit_readback_setup_seconds=ready - generated,
        assembly_seconds=assembled - ready,
        solve_seconds=solved - assembled,
        total_seconds=perf_counter() - start,
        worker_peak_bytes=worker_peak_bytes(),
    )


def _settings(
    args: argparse.Namespace,
    parser: argparse.ArgumentParser,
) -> list[tuple[str, str, int, int]]:
    settings = [
        (case, route, n, level)
        for case, fan in ([(c, 3) for c in IGES] if args.iges else [(CASE, 3), ("tube.step", 4)])
        for route in ["fan10", "gmsh10", "gmsh4"]
        for n, level in ([(fan, 0), (fan, 1)] if route == "fan10" else [(12, 0), (24, 0)])
    ]
    if args.recovered:
        settings = [
            *[("t20.iges", "fan10", n, 0) for n in (3, 4, 5)],
            ("t20.iges", "gmsh10", 12, 0),
        ]
    if args.cell_pieces:
        if not args.recovered:
            parser.error("--cell-pieces requires --recovered")
        settings = [
            (case, route, divisions, 0)
            for case in (CASE, "t20.iges", "tube.step")
            for route, divisions in (("fan10", 5), ("gmsh10", 12))
        ]
        settings.append(("tube.step", "fan10", 4, 0))
    if args.normal_trial or args.flip_trial or args.shift_trial:
        settings = [s for s in settings if s[1] == "fan10"]
    if args.frame_study:
        settings = [
            (case, route, n, 0)
            for case in (
                "tube.step",
                "tube.iges",
                "tilted-offset-tube.step",
                "tilted-offset-tube.iges",
                "notch.step",
            )
            for route, n in (
                ("fan10", 4),
                ("frame10", 4),
                ("fan10", 5),
                ("frame10", 5),
                ("gmsh10", 12),
            )
        ]
        settings += [
            (case, route + "-straight", n, level)
            for case, route, n, level in settings
            if case.startswith("tilted")
        ]
    return _notch_settings(args, settings)


def _notch_settings(
    args: argparse.Namespace,
    settings: list[tuple[str, str, int, int]],
) -> list[tuple[str, str, int, int]]:
    if args.iterative_study:
        args.radial_study = True
    if args.radial_study:
        args.notch_study = True
    if args.notch_study:
        settings = [
            (case, route, n, 0)
            for case in ("notch.step", "notch.iges")
            for route, n in (("local10", 4), ("local10", 5), ("prism10", 12), ("gmsh10", 12))
        ]
        if args.radial_study:
            settings = [
                (case, "radial10" if route == "local10" else route, n, level)
                for case, route, n, level in settings
            ]
        settings.extend([
            ("notch.iges", "gmsh10-sewn", 12, 0),
            ("tube.step", "fan10", 4, 0),
            (CASE, "fan10", 5, 0),
        ])
    if args.radial_study:
        settings.append(("tube.step", "radial10", 4, 0))
    if args.iterative_study:
        settings.extend(
            (case, "iterative10", n, 0)
            for case, route, n, _ in settings.copy()
            if route == "radial10"
        )
        settings.extend((case, "radial-iterative10", 5, 0) for case in ("notch.step", "notch.iges"))
    if args.coarse_notch:
        args.notch_study = True
        settings = [
            (case, route, n, 0)
            for case in ("notch.step", "notch.iges", "rotated-notch.step", "rotated-notch.iges")
            for route in ("iterative10", "prism10", "gmsh10")
            for n in range(1, 5)
        ]
    return settings


def main() -> None:
    """Run the selected cubic-field trials and write each result as it finishes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--iges", action="store_true")
    parser.add_argument("--recovered", type=Path)
    parser.add_argument(
        "--cell-pieces",
        action="store_true",
        help="Compare five fan divisions on STEP, recovered IGES and tube",
    )
    trials = parser.add_mutually_exclusive_group()
    trials.add_argument("--centroid-trial", action="store_true")
    trials.add_argument("--normal-trial", action="store_true")
    trials.add_argument("--flip-trial", action="store_true")
    trials.add_argument("--shift-trial", action="store_true")
    parser.add_argument("--frame-study", action="store_true")
    parser.add_argument("--iterative-study", action="store_true")
    parser.add_argument("--radial-study", action="store_true")
    parser.add_argument("--notch-study", action="store_true")
    parser.add_argument("--coarse-notch", action="store_true")
    args = parser.parse_args()
    settings = _settings(args, parser)
    result = {
        "flip_trial": args.flip_trial,
        "shift_trial": args.shift_trial,
        "normal_trial": args.normal_trial,
        "centroid_trial": args.centroid_trial,
        "configuration": _configuration(),
        "script_sha256": _digest(Path(__file__)),
        "partition_script_sha256": _digest(Path(_generate.__code__.co_filename)),
        "recovered_sha256": _digest(args.recovered) if args.recovered else None,
        "fan_binary_sha256": _digest(Path(FAN)),
        "gmsh_options": OPTIONS,
        "notch_trial_sha256": _digest(
            Path(_generate.__code__.co_filename).with_name("cad_notch_visibility.py"),
        )
        if args.notch_study
        else None,
        "runs": [],
    }
    if args.iges:
        result["imports"] = {
            c: {
                **_inspect(FIXTURES.parent / "partition" / c),
                **correspondence(FIXTURES.parent / "partition" / c, _wheel_files()[0][CASE]),
            }
            for c in IGES
        }
    jobs = [
        (s, repeat)
        for s in settings
        for repeat in range(
            3 if args.coarse_notch else 1 if args.frame_study or args.notch_study else 2,
        )
    ]
    labels = [f"{c} {r} {n} L{level} #{i + 1}" for (c, r, n, level), i in jobs]
    with Job(parts=labels) as job:
        for (setting, repeat), label in zip(jobs, labels, strict=True):
            with job.part(label) as part:
                part.update(0, "Generate, verify and solve", divisions=setting[2], force=True)
                size_mm = setting[2] if args.coarse_notch and setting[1] != "iterative10" else None
                started = perf_counter()
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        recovered = args.recovered if setting[0] == "t20.iges" else None
                        row = pool.apply_async(
                            evaluate,
                            (*setting, recovered),
                            {
                                "centroid_trial": args.centroid_trial,
                                "normal_trial": args.normal_trial,
                                "flip_trial": args.flip_trial,
                                "shift_trial": args.shift_trial,
                                "frame_study": args.frame_study or args.notch_study,
                                "size_mm": size_mm,
                            },
                        ).get(30 if "iterative" in setting[1] else 180)
                except Exception as exc:  # ruff: ignore[blind-except] - Retain every failed benchmark case in the output.
                    row = {
                        "status": "failed",
                        "reason": repr(exc),
                        "elapsed_seconds": perf_counter() - started,
                    }
                    if hasattr(exc, "trial"):
                        row[
                            "radial_split"
                            if setting[1] == "radial10" or "iterative" in setting[1]
                            else "local_split"
                        ] = exc.trial
                case, route, divisions, level = setting
                result["runs"].append(
                    dict(
                        case=case,
                        route=route,
                        **({"size_mm": size_mm} if size_mm else {"divisions": divisions}),
                        worker_wall_seconds=perf_counter() - started,
                        red_level=level,
                        repeat=repeat + 1,
                        **row,
                    ),
                )
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
