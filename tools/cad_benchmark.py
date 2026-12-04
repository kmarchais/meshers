# Copyright (c) 2026 Kevin Marchais

"""Compare CAD-to-Tet4 routes on the same serialized STEP and IGES geometry."""

from __future__ import annotations

import argparse
import contextlib
import datetime as dt
import hashlib
import importlib
import importlib.metadata
import itertools
import json
import math
import os
import platform
import statistics
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolate each native mesher.
import sys
import tempfile
import time
from dataclasses import asdict, dataclass
from importlib.util import find_spec
from pathlib import Path
from typing import TYPE_CHECKING, cast

if __package__:
    from .benchmark_hardware import hardware_snapshot
    from .commands import run_command
else:
    from benchmark_hardware import hardware_snapshot
    from commands import run_command

if TYPE_CHECKING:
    from collections.abc import Callable
    from types import ModuleType

    from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parents[1]
CAD = ROOT / "benchmarks" / "cad"
FIXTURES = CAD / "fixtures"
GMSH_VERSION = "4.15.2"
SWEEP_HEIGHT_MM = 4.0
SWEEP_TOL = 1e-6  # Absolute comparison in the units of each CAD quantity.
ROUTES = ("gmsh-delaunay", "gmsh-hxt", "meshers")
CASES = ("box", "tube", "plate")
THREADS = dict.fromkeys(
    (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "RAYON_NUM_THREADS",
        "VTK_SMP_MAX_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ),
    "1",
)
OPTIONS = {
    "General.Terminal": 0,
    "General.NumThreads": 1,
    "Mesh.RandomSeed": 1,
    "Mesh.Algorithm": 6,
    "Mesh.ElementOrder": 1,
    "Mesh.Optimize": 1,
    "Mesh.OptimizeNetgen": 0,
    "Mesh.MeshSizeFromCurvature": 0,
    "Mesh.MeshSizeFromPoints": 1,
    "Mesh.MeshSizeExtendFromBoundary": 1,
    "Geometry.OCCSewFaces": 0,
}


def _digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _hashes() -> dict[str, str]:
    return {
        name: digest
        for line in (FIXTURES / "SHA256SUMS").read_text().splitlines()
        for digest, name in [line.split()]
    }


def _prepare_gmsh_sweep(
    gmsh: ModuleType,
    volume: int,
    height: float,
    layers: int,
) -> dict[int, int]:
    """Extrude the pinned solid's lower cap along the fixture's known translation.

    Returns:
        The original face tag for each swept face.

    Raises:
        ValueError: The cap, swept volume or face map fails the fixture checks.
    """
    occ = gmsh.model.occ

    def face_signature(tag: int) -> tuple[float, ...]:
        return (occ.getMass(2, tag), *occ.getCenterOfMass(2, tag), *occ.getBoundingBox(2, tag))

    original = {tag: face_signature(tag) for _, tag in gmsh.model.getEntities(2)}
    original_volume = occ.getMass(3, volume)
    caps = [
        tag
        for tag in original
        if max(abs(z) for z in occ.getBoundingBox(2, tag)[2::3]) <= SWEEP_TOL
    ]
    if len(caps) != 1:
        msg = "Expected one imported cap in the z=0 plane"
        raise ValueError(msg)
    cap = occ.copy([(2, caps[0])])
    occ.remove([(3, volume)], recursive=True)
    occ.extrude(cap, 0, 0, height, numElements=[layers], recombine=False)
    occ.synchronize()
    [(_, swept_volume)] = gmsh.model.getEntities(3)
    if abs(occ.getMass(3, swept_volume) - original_volume) > SWEEP_TOL:
        msg = "Swept CAD volume differs from imported solid"
        raise ValueError(msg)
    face_tags = {}
    for _, tag in gmsh.model.getEntities(2):
        swept = face_signature(tag)
        matches = [
            old
            for old, signature in original.items()
            if all(abs(a - b) <= SWEEP_TOL for a, b in zip(swept, signature, strict=True))
        ]
        if len(matches) != 1:
            msg = f"Swept face {tag} has {len(matches)} matches among imported faces"
            raise ValueError(msg)
        face_tags[tag] = matches[0]
    if sorted(face_tags.values()) != sorted(original):
        msg = "Swept boundary does not cover each imported CAD face exactly once"
        raise ValueError(msg)
    return face_tags


def _size_circle_edges(gmsh: ModuleType, size: float, sag: float) -> None:
    for _, tag in gmsh.model.getEntities(1):
        kind = gmsh.model.getType(1, tag)
        if kind == "Line":
            continue
        if kind != "Circle":
            msg = f"The chord-control reference requires line or circle edges, found {kind}"
            raise ValueError(msg)
        lo, hi = gmsh.model.getParametrizationBounds(1, tag)
        curvature = gmsh.model.getCurvature(1, tag, (lo + hi) / 2)[0]
        radius = 1 / float(curvature)
        angle = 4 * math.asin(math.sqrt(min(0.25, 0.5 * (sag / radius))))
        arc_length = gmsh.model.occ.getMass(1, tag)
        count = arc_length / min(size, radius * angle) if angle else math.inf
        if count >= 2**31 - 1:
            msg = "Requested chord tolerance exceeds the Gmsh curve discretization limit"
            raise ValueError(msg)
        gmsh.model.mesh.setTransfiniteCurve(tag, math.ceil(count) + 1)


def _sew_frustum(gmsh: ModuleType, repair: dict) -> dict[int, int]:
    occ = gmsh.model.occ
    started = time.perf_counter()
    centers = {tag: occ.getCenterOfMass(2, tag) for _, tag in occ.getEntities(2)}
    settings = {
        "tolerance": 1e-5,
        "fixDegenerated": False,
        "fixSmallEdges": False,
        "fixSmallFaces": False,
        "sewFaces": True,
        "makeSolids": True,
    }
    occ.healShapes(**settings)
    repaired_tags = {}
    for _, tag in occ.getEntities(2):
        center = occ.getCenterOfMass(2, tag)
        matches = [
            key for key, xyz in centers.items() if math.dist(xyz, center) <= settings["tolerance"]
        ]
        if len(matches) != 1:
            msg = "Ambiguous repaired frustum face"
            raise ValueError(msg)
        repaired_tags[tag] = matches[0]
    if sorted(repaired_tags.values()) != sorted(centers):
        msg = "Repair changed the frustum face correspondence"
        raise ValueError(msg)
    repair.update(
        settings=settings,
        repaired_to_original=repaired_tags,
        repair_and_relabel_seconds=time.perf_counter() - started,
    )

    return repaired_tags


def _gmsh_arrays(  # ruff: ignore[complex-structure, too-many-arguments] - shared CAD routes.
    gmsh: ModuleType,
    path: Path,
    size: float,
    route: str,
    chord_tolerance: float | None = None,
    *,
    prepare: Callable[[ModuleType], object] | None = None,
    curvature_segments: int = 0,
    import_options: dict[str, int] | None = None,
    repair: dict | None = None,
    sweep: tuple[float, int] | None = None,
) -> tuple[NDArray, ...]:
    import numpy as np  # ruff: ignore[import-outside-top-level] - import only in the worker.

    gmsh.initialize(readConfigFiles=False)
    try:
        version = gmsh.option.getString("General.Version")
        if version != GMSH_VERSION:
            msg = f"Expected libgmsh {GMSH_VERSION}, found {version}"
            raise ValueError(msg)
        for option, value in (OPTIONS | (import_options or {})).items():
            gmsh.option.setNumber(option, value)
        gmsh.option.setNumber("Mesh.Algorithm3D", 10 if route == "gmsh-hxt" else 1)
        if (
            route == "gmsh-hxt"
            and "Hxt" not in gmsh.option.getString("General.BuildOptions").split()
        ):
            msg = "HXT is unavailable in this Gmsh build"
            raise RuntimeError(msg)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_segments)
        gmsh.option.setNumber("Mesh.MeshSizeMin", 0 if curvature_segments else size)
        gmsh.option.setNumber("Mesh.MeshSizeMax", size)
        gmsh.model.occ.importShapes(str(path))
        repaired_tags = _sew_frustum(gmsh, repair) if repair is not None else None
        gmsh.model.occ.synchronize()
        if prepare is not None:
            prepare(gmsh)
        volumes = gmsh.model.getEntities(3)
        if len(volumes) != 1:
            msg = "Expected one imported CAD volume"
            raise ValueError(msg)
        face_tags = (
            _prepare_gmsh_sweep(
                gmsh,
                volumes[0][1],
                *(sweep or (SWEEP_HEIGHT_MM, math.ceil(SWEEP_HEIGHT_MM / size))),
            )
            if route == "gmsh-sweep"
            else {tag: tag for _, tag in gmsh.model.getEntities(2)}
        )
        if repaired_tags is not None:
            face_tags = repaired_tags
        if chord_tolerance is not None:
            _size_circle_edges(gmsh, size, chord_tolerance)
        gmsh.model.mesh.generate(3)
        node_ids, coordinates, _ = gmsh.model.mesh.getNodes()
        # Node tags need not be consecutive or arrive in sorted order.
        order = np.argsort(node_ids)
        ordered_ids = node_ids[order]

        def indices(dim: int, entity: int, kind: int, width: int) -> NDArray:
            types, _, nodes = gmsh.model.mesh.getElements(dim, entity)
            if list(types) != [kind]:
                msg = f"Expected Gmsh element type {kind}, got {list(types)}"
                raise ValueError(msg)
            local = np.searchsorted(ordered_ids, nodes[0])
            if not np.array_equal(ordered_ids[local], nodes[0]):
                msg = "Gmsh element references an unknown node"
                raise ValueError(msg)
            return local.reshape(-1, width)

        tets = indices(3, -1, 4, 4)
        boundary, tags = [], []
        for tag, original_tag in face_tags.items():
            triangles = indices(2, tag, 2, 3)
            boundary.append(triangles)
            tags.append(np.full(len(triangles), original_tag, dtype=np.int64))
        return coordinates.reshape(-1, 3)[order], tets, np.vstack(boundary), np.concatenate(tags)
    finally:
        gmsh.finalize()


@dataclass(frozen=True)
class _Trial:
    route: str
    filename: str
    size: float
    tube_fea: bool
    chord_tolerance: float | None


def _worker(trial: _Trial, output: Path) -> None:
    path = (FIXTURES / trial.filename).relative_to(ROOT)
    actual_hash = _digest(path)
    if actual_hash != _hashes()[trial.filename]:
        msg = f"Fixture SHA-256 mismatch for {trial.filename}"
        raise ValueError(msg)
    memory = importlib.import_module("psutil" if sys.platform == "win32" else "resource")
    cold_start = time.perf_counter()
    if trial.route in {"meshers", "meshers-annular", "meshers-lattice-prism"}:
        generate = importlib.import_module("meshers").generate_cad
        importlib.import_module("OCP")
        started = time.perf_counter()
        mesh = generate(
            path,
            size=trial.size,
            method=trial.route.removeprefix("meshers-") if trial.route != "meshers" else "prism",
            chord_tolerance=trial.chord_tolerance,
        )
        arrays = (mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    else:
        gmsh = importlib.import_module("gmsh")

        if gmsh.__version__ != GMSH_VERSION:
            msg = f"Expected Gmsh {GMSH_VERSION}, found {gmsh.__version__}"
            raise ValueError(msg)
        started = time.perf_counter()
        arrays = _gmsh_arrays(gmsh, path, trial.size, trial.route, trial.chord_tolerance)
    finished = time.perf_counter()
    elapsed = finished - started
    peak = (
        memory.Process().memory_info().peak_wset
        if sys.platform == "win32"
        else memory.getrusage(memory.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == "darwin" else 1024)
    )
    row: dict = {
        "import_to_array_seconds": elapsed,
        "backend_load_to_array_seconds": finished - cold_start,
        "peak_process_bytes": peak,
    }
    # A native exception during a subsequent audit still leaves the measured time and peak.
    output.write_text(json.dumps(row), encoding="utf-8")
    if trial.tube_fea and path.stem == "tube":
        # Run before the geometry audit so the solve peak excludes VTK and its search trees.
        try:
            row["fea"] = importlib.import_module("demos.solver.cad_tube").solve_tube(*arrays)
            row["mesh_and_fea_seconds"] = elapsed + cast("float", row["fea"]["fea_seconds"])
        except (ValueError, RuntimeError) as error:
            row["fea"] = {"accepted": False, "error": str(error)}
        output.write_text(json.dumps(row, allow_nan=False), encoding="utf-8")
    metrics = importlib.import_module("benchmarks.cad.metrics").measure(path.stem, *arrays)
    row.update(status="ok" if metrics["valid"] else "invalid_mesh", metrics=metrics)
    output.write_text(json.dumps(row, allow_nan=False), encoding="utf-8")


def _version(name: str) -> str | None:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def _configuration() -> dict:
    git_head = None
    if (ROOT / ".git").exists():
        git_head = run_command(
            "git",
            "rev-parse",
            "HEAD",
            cwd=ROOT,
            stdout_encoding="utf-8",
        ).stdout.strip()

    code_hashes = {
        str(path.relative_to(ROOT).as_posix()): _digest(path)
        for path in (
            Path(__file__).resolve(),
            CAD / "metrics.py",
            FIXTURES / "SHA256SUMS",
            ROOT / "demos/solver/cad_tube.py",
        )
    }
    # Identify the installed implementation even for an editable, uncommitted build.
    spec = find_spec("meshers")
    installed = {}
    if spec and spec.origin:
        package = Path(spec.origin).parent
        for pattern in ("*.py", "*.so", "*.pyd"):
            for path in sorted(package.glob(pattern)):
                installed[path.name] = _digest(path)
    return {
        "utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "hardware": hardware_snapshot(),
        "python": platform.python_version(),
        "versions": {
            name: _version(name)
            for name in (
                "gmsh",
                "cadquery-ocp-novtk",
                "numpy",
                "scipy",
                "vtk",
                "meshers",
            )
        },
        "git_head": git_head,
        "script_sha256": code_hashes,
        "installed_meshers_sha256": installed,
        "thread_environment": THREADS,
        "gmsh_options": OPTIONS,
        "gmsh_algorithm_3d": {"gmsh-delaunay": 1, "gmsh-hxt": 10, "gmsh-sweep": 1},
        "gmsh_sweep": {
            "cap_z_mm": 0.0,
            "translation_mm": [0.0, 0.0, SWEEP_HEIGHT_MM],
            "layers": "ceil(translation_length_mm / size_mm)",
            "recombine": False,
            "cad_absolute_tolerance": SWEEP_TOL,
        },
    }


def _run(trial: _Trial, timeout: float) -> dict:
    with tempfile.TemporaryDirectory() as folder:
        result = Path(folder) / "sample.json"
        command = [
            sys.executable,
            "-m",
            "tools.cad_benchmark",
            "_worker",
            json.dumps(asdict(trial)),
            str(result),
        ]
        start = time.perf_counter()
        try:
            completed = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed interpreter, separate arguments.
                command,
                cwd=ROOT,
                env={**os.environ, **THREADS},
                capture_output=True,
                text=True,
                errors="replace",
                timeout=timeout,
                check=False,
            )
        except subprocess.TimeoutExpired:
            return {"status": "timeout", "timeout_seconds": timeout}
        record = json.loads(result.read_text(encoding="utf-8")) if result.exists() else {}
        if completed.returncode or "status" not in record:
            error = completed.stderr.strip().splitlines()
            record.update(
                status="error",
                exit_code=completed.returncode,
                error=error[-1].replace(str(ROOT), "<repo>").replace(str(Path.home()), "<home>")
                if error
                else "Worker exited before writing a complete result",
            )
        record["worker_wall_seconds"] = time.perf_counter() - start
        return record


def _summary(
    rows: list[dict],
    distance: float,
    volume: float,
    repeats: int,
    minimum_quality: float = 0.0,
) -> tuple[list[dict], list[dict]]:
    fixed_size = []
    fastest: dict[tuple, dict | None] = {}
    fastest_fea: dict[tuple, dict | None] = {}
    keys = ("fixture", "route", "size_mm")
    for group, samples in itertools.groupby(
        sorted(rows, key=lambda x: tuple(x[k] for k in keys)),
        key=lambda x: tuple(x[k] for k in keys),
    ):
        runs = list(samples)
        good = [row for row in runs if row["status"] == "ok"]
        eligible = len(good) == len(runs) == repeats and all(
            row["metrics"]["two_sided_max_mm"] <= distance
            and row["metrics"]["relative_volume_error"] <= volume
            and row["metrics"]["mmg_quality"]["min"] >= minimum_quality
            for row in good
        )
        item = {
            **dict(zip(keys, group, strict=True)),
            "runs": len(runs),
            "valid_runs": len(good),
            "meets_geometry_target_every_repeat": eligible,
        }
        key = group[:2]
        previous = fastest.setdefault(key, None)
        if good:
            item.update(
                median_import_to_array_seconds=statistics.median(
                    r["import_to_array_seconds"] for r in good
                ),
                median_peak_process_bytes=statistics.median(r["peak_process_bytes"] for r in good),
                median_nodes=statistics.median(r["metrics"]["nodes"] for r in good),
                median_tetrahedra=statistics.median(r["metrics"]["tetrahedra"] for r in good),
                worst_min_mmg_quality=min(r["metrics"]["mmg_quality"]["min"] for r in good),
                worst_p05_mmg_quality=min(r["metrics"]["mmg_quality"]["p05"] for r in good),
                worst_two_sided_mm=max(r["metrics"]["two_sided_max_mm"] for r in good),
                worst_relative_volume_error=max(
                    r["metrics"]["relative_volume_error"] for r in good
                ),
            )
        if any("fea" in row for row in good):
            fea_ok = eligible and all(row.get("fea", {}).get("accepted") for row in good)
            item["meets_geometry_and_fea_targets_every_repeat"] = fea_ok
            previous_fea = fastest_fea.setdefault(key, None)
            if all("mesh_and_fea_seconds" in row for row in good):
                item["median_mesh_and_fea_seconds"] = statistics.median(
                    row["mesh_and_fea_seconds"] for row in good
                )
                item["worst_bore_expansion_relative_error"] = max(
                    row["fea"]["relative_error"] for row in good
                )
                if fea_ok and (
                    previous_fea is None
                    or item["median_mesh_and_fea_seconds"]
                    < previous_fea["median_mesh_and_fea_seconds"]
                ):
                    fastest_fea[key] = item
        fixed_size.append(item)
        if eligible and (
            previous is None
            or item["median_import_to_array_seconds"] < previous["median_import_to_array_seconds"]
        ):
            fastest[key] = item
    return fixed_size, [
        {
            "fixture": file,
            "route": route,
            "fastest_qualifying_tested_setting": item,
            **(
                {"fastest_setting_meeting_geometry_and_fea": fastest_fea[file, route]}
                if (file, route) in fastest_fea
                else {}
            ),
        }
        for (file, route), item in fastest.items()
    ]


def _positive(value: str) -> float:
    x = float(value)
    if not math.isfinite(x) or x <= 0:
        msg = "expected a finite positive value"
        raise argparse.ArgumentTypeError(msg)
    return x


def main() -> None:
    """Run fresh worker processes and retain each result in the configuration snapshot."""
    if sys.argv[1:2] == ["_worker"]:
        encoded, output = sys.argv[2:]
        _worker(_Trial(**json.loads(encoded)), Path(output))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs="+", choices=CASES, default=list(CASES))
    parser.add_argument("--format", nargs="+", choices=("step", "iges"), default=["step", "iges"])
    parser.add_argument(
        "--route",
        nargs="+",
        choices=(*ROUTES, "meshers-annular", "meshers-lattice-prism", "gmsh-sweep"),
        default=list(ROUTES),
    )
    parser.add_argument("--size", nargs="+", type=_positive, default=[2.0], metavar="MM")
    parser.add_argument(
        "--tube-fea",
        action="store_true",
        help="Solve the tube under internal pressure and require 1%% bore expansion accuracy.",
    )
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument(
        "--chord-tolerance-mm",
        type=_positive,
        help="Set the circular edge sag requested from each mesher.",
    )
    parser.add_argument("--minimum-mmg-quality", type=float, default=0.0)
    parser.add_argument("--distance-mm", type=_positive, default=0.1)
    parser.add_argument("--relative-volume-error", type=_positive, default=0.01)
    parser.add_argument("--timeout-seconds", type=_positive, default=300.0)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be at least one")
    if not 0 <= args.minimum_mmg_quality <= 1:
        parser.error("--minimum-mmg-quality must be between 0 and 1")
    hashes = _hashes()
    runs = [
        (f"{case}.{ext}", route, size, rep + 1)
        for rep in range(args.repeats)
        for case, ext, size in itertools.product(args.case, args.format, args.size)
        for route in (args.route if rep % 2 == 0 else reversed(args.route))
    ]
    rows = []
    snapshot = {
        "configuration": _configuration(),
        "fixtures_sha256": hashes,
        "holdout": "plate",
        "target": {
            "distance_mm": args.distance_mm,
            "relative_volume_error": args.relative_volume_error,
            "minimum_mmg_quality": args.minimum_mmg_quality,
        },
        "requested": {
            "cases": args.case,
            "formats": args.format,
            "routes": args.route,
            "sizes_mm": args.size,
            "repeats": args.repeats,
            "tube_fea": args.tube_fea,
            "chord_tolerance_mm": args.chord_tolerance_mm,
            "worker_timeout_seconds": args.timeout_seconds,
        },
        "runs": rows,
    }
    progress = contextlib.nullcontext()
    if os.getenv("PUEUE_WORKER_ID"):
        progress = importlib.import_module("pueue_progress").Job(
            parts=[f"{name} {route} {size:g} mm repeat {rep}" for name, route, size, rep in runs],
        )

    args.output.parent.mkdir(exist_ok=True, parents=True)
    with progress as job:
        for filename, route, size, repeat in runs:
            label = f"{filename} {route} {size:g} mm repeat {repeat}"
            part = job.part(label) if job else contextlib.nullcontext()
            with part as sample:
                if sample:
                    sample.update(0, label, size_mm=size, force=True)
                trial = _Trial(route, filename, size, args.tube_fea, args.chord_tolerance_mm)
                data = _run(trial, args.timeout_seconds)
                if sample:
                    sample.update(
                        1,
                        label,
                        generation_s=data.get("import_to_array_seconds", 0),
                        force=True,
                    )
            rows.append({
                "fixture": filename,
                "fixture_sha256": hashes[filename],
                "route": route,
                "size_mm": size,
                "repeat": repeat,
                **data,
            })
            if job:
                job.result(
                    label,
                    measured=int(data["status"] == "ok"),
                    seconds=data.get("import_to_array_seconds", 0),
                )
            snapshot["complete"] = len(rows) == len(runs)
            snapshot["fixed_size"], snapshot["fixed_geometry_error"] = _summary(
                rows,
                args.distance_mm,
                args.relative_volume_error,
                args.repeats,
                args.minimum_mmg_quality,
            )
            tmp = args.output.with_suffix(args.output.suffix + ".tmp")
            tmp.write_text(json.dumps(snapshot, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            tmp.replace(args.output)


if __name__ == "__main__":
    main()
