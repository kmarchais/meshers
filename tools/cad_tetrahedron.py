# Copyright (c) 2026 Kevin Marchais

"""Compare three CAD meshers at matched manufactured elasticity error on a 6 mm tetrahedron."""

from __future__ import annotations

import argparse
import contextlib
import importlib
import itertools
import json
import os
import statistics
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolate each native worker.
import sys
import tempfile
import time
from pathlib import Path
from typing import TYPE_CHECKING

import psutil

from tools import cad_benchmark as benchmark

if TYPE_CHECKING:
    from collections.abc import Generator
    from types import ModuleType

    from pueue_progress import Part

FOLDER = benchmark.CAD / "tetrahedron"
SOLVER = benchmark.ROOT / "demos" / "solver"
ROUTES = ("polyhedral", "gmsh-delaunay", "gmsh-hxt")
DIVISIONS = (4, 6, 8, 10, 12, 16)
MAX_TETS = 100_000
TIMEOUT = 120
RSS_LIMIT = 2 * 1024**3
VOLUME_LIMIT = 1e-7
DISTANCE_MM = 1e-5
RELATIVE_L2 = 0.05
RELATIVE_ENERGY = 0.2
STAGES = {"meshing": 0.05, "elasticity": 0.35, "geometry": 0.65, "complete": 1.0}


def _save(path: Path, data: dict) -> None:
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(path)


def worker_peak_bytes() -> int:
    """Return this worker's peak resident memory after exec, in bytes."""
    if sys.platform.startswith("linux"):
        # Linux getrusage can carry the parent's higher pre-exec RSS into a fresh worker.
        values = Path("/proc/self/status").read_text(encoding="ascii").splitlines()
        return 1024 * int(next(line.split()[1] for line in values if line.startswith("VmHWM:")))
    if sys.platform == "win32":
        return psutil.Process().memory_info().peak_wset
    resource = importlib.import_module("resource")
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
        1 if sys.platform == "darwin" else 1024
    )


@contextlib.contextmanager
def _time_occt_sewing() -> Generator[dict]:
    importer = importlib.import_module("meshers._cad_import")
    repair = {
        "tolerance_mm": importer.LINEAR_MM,
        "algorithm": "BRepBuilderAPI_Sewing",
        "sew": True,
        "analyze_degenerate": True,
        "cut_free_edges": True,
        "non_manifold": False,
    }

    class TimedSewing(importer.BRepBuilderAPI_Sewing):
        def Perform(self) -> None:  # ruff: ignore[invalid-function-name] - OCCT override.
            started = time.perf_counter()
            super().Perform()
            repair["perform_seconds"] = time.perf_counter() - started

    original = importer.BRepBuilderAPI_Sewing
    importer.BRepBuilderAPI_Sewing = TimedSewing
    try:
        yield repair
    finally:
        importer.BRepBuilderAPI_Sewing = original


def _quadratic_gmsh(tet: ModuleType, path: Path, size: float, repair: dict | None) -> tuple:
    def sew(model: ModuleType) -> None:
        benchmark._sew_frustum(model, repair)  # ruff: ignore[private-member-access] - same sewing controls as Tet4.
        model.model.occ.synchronize()

    points, cells, faces, tags = tet.gmsh_quadratic(
        path,
        size,
        prepare=sew if repair is not None else None,
    )
    if repair is not None:
        original = tags.copy()
        for new, old in repair["repaired_to_original"].items():
            tags[original == new] = old
    return points, cells, faces, tags


def _planar_corners(arrays: tuple, row: dict) -> tuple:
    import numpy as np  # ruff: ignore[import-outside-top-level] - worker only.

    tet = importlib.import_module("cad_tube_quadratic")
    points, cells, faces, tags = arrays
    tet.quadratic_exterior(*arrays)
    corner_ids, inverse = np.unique(cells[:, :4], return_inverse=True)
    midpoints = points[cells[:, :4][:, tet.TET_EDGES]].mean(axis=2)
    deviation = float(np.linalg.norm(points[cells[:, 4:]] - midpoints, axis=2).max())
    row["maximum_midside_offset_mm"] = deviation
    if deviation > DISTANCE_MM / 100:
        msg = "Planar Tet10 midside departs from its edge midpoint"
        raise ValueError(msg)
    return (
        points[corner_ids],
        inverse.reshape(-1, 4),
        corner_ids.searchsorted(faces[:, :3]),
        tags,
    )


def _worker(route: str, suffix: str, size: float, output: Path) -> None:  # ruff: ignore[too-many-locals, too-many-statements, complex-structure, too-many-branches] - per-stage provenance and measurements.
    route, _, degree = route.partition("-tet")
    quadratic = degree == "10"
    frustum = suffix.startswith("frustum-")
    path = (
        benchmark.CAD / "frustum" / ("frustum.iges" if "iges" in suffix else "frustum.step")
        if frustum
        else FOLDER / f"tetrahedron.{suffix}"
    )
    row = {"stage": "meshing"}
    _save(output, row)
    start = time.perf_counter()
    if route in {"polyhedral", "mapped"}:
        meshers = importlib.import_module("meshers")
        importlib.import_module("meshers._cad_polyhedral")
        sewing = _time_occt_sewing() if suffix == "frustum-iges" else contextlib.nullcontext()
        with sewing as repair:
            row["repair"] = repair
            loaded = time.perf_counter()
            mesh = meshers.generate_cad(
                path,
                method=route,
                size=size,
                max_tetrahedra=MAX_TETS,
                order=2 if quadratic else 1,
            )
        if mesh.diagnostics["backend"] != f"cad-{route}":
            msg = "Unexpected CAD backend"
            raise ValueError(msg)
        arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    else:
        gmsh = importlib.import_module("gmsh")
        repair = {} if suffix == "frustum-iges" else None
        row["repair"] = repair
        _save(output, row)
        if quadratic:
            tet = importlib.import_module("cad_tube_quadratic")

            loaded = time.perf_counter()
            arrays = _quadratic_gmsh(tet, path, size, repair)
        else:
            loaded = time.perf_counter()
            arrays = benchmark._gmsh_arrays(gmsh, path, size, route, repair=repair)  # ruff: ignore[private-member-access] - same CAD import and controls as fixture study.
    end = time.perf_counter()
    row.update(
        stage="elasticity",
        mesh_seconds=end - loaded,
        backend_load_seconds=loaded - start,
        mesh_peak_bytes=worker_peak_bytes(),
        nodes=len(arrays[0]),
        tetrahedra=len(arrays[1]),
    )
    _save(output, row)
    if row["tetrahedra"] > MAX_TETS:
        row.update(status="over_cell_budget", stage="complete")
        _save(output, row)
        return
    solver_start = time.perf_counter()
    fea = importlib.import_module("cad_tetrahedron")
    if quadratic:
        importlib.import_module("cad_tube_quadratic")
    row["solver_load_seconds"] = time.perf_counter() - solver_start
    try:
        row["fea"] = fea.solve(*arrays, distance_mm=DISTANCE_MM, frustum=frustum)
        combined = (
            row["mesh_seconds"] + row["fea"]["assembly_seconds"] + row["fea"]["solve_seconds"]
        )
        row["mesh_assembly_solve_seconds"] = combined
        row["cold_mesh_assembly_solve_seconds"] = (
            combined + row["backend_load_seconds"] + row["solver_load_seconds"]
        )
    except (ValueError, RuntimeError) as error:
        row["fea_error"] = str(error)
    row.update(stage="geometry", peak_through_fea_errors_bytes=worker_peak_bytes())
    _save(output, row)
    audit = importlib.import_module("tools.cad_corpus")
    if quadratic:
        arrays = _planar_corners(arrays, row)
    mesh_audit = audit._audit(path, audit._inspect(path), arrays)  # ruff: ignore[private-member-access] - independently audit trimmed OCC faces on the arrays consumed by the solver.
    row["audit"] = mesh_audit
    status = mesh_audit["status"]
    if status == "ok" and (
        mesh_audit["sampled_two_sided_max_mm"] > DISTANCE_MM
        or mesh_audit["relative_volume_error"] > VOLUME_LIMIT
    ):
        status = "outside_geometry_tolerance"
    if status == "ok":
        if "fea_error" in row:
            status = "fea_error"
        elif (
            row["fea"]["relative_l2"] > RELATIVE_L2
            or row["fea"]["relative_energy"] > RELATIVE_ENERGY
        ):
            status = "outside_fea_tolerance"
    row.update(status=status, stage="complete", peak_through_audit_bytes=worker_peak_bytes())
    _save(output, row)


def _run(route: str, suffix: str, size: float, part: Part | None) -> dict:
    env = {**os.environ, **benchmark.THREADS}
    # convergence.py is also a standalone demo; its helper imports are local to demos/solver.
    env["PYTHONPATH"] = os.pathsep.join([str(SOLVER), env.get("PYTHONPATH", "")])
    with tempfile.TemporaryDirectory() as folder:
        result = Path(folder) / "row.json"
        log = Path(folder) / "worker.log"
        cmd = [
            sys.executable,
            "-m",
            "tools.cad_tetrahedron",
            "_worker",
            route,
            suffix,
            str(size),
            str(result),
        ]
        started = time.monotonic()
        limit = None
        with (
            log.open("w", encoding="utf-8") as stream,
            subprocess.Popen(  # ruff: ignore[subprocess-without-shell-equals-true] - explicit interpreter and arguments.
                cmd,
                env=env,
                cwd=benchmark.ROOT,
                stdout=stream,
                stderr=subprocess.STDOUT,
            ) as process,
        ):
            probe = psutil.Process(process.pid)
            while process.poll() is None:
                elapsed = time.monotonic() - started
                try:
                    rss = probe.memory_info().rss
                except psutil.NoSuchProcess:
                    break
                if rss > RSS_LIMIT or elapsed > TIMEOUT:
                    limit = "rss_limit" if rss > RSS_LIMIT else "timeout"
                    process.kill()
                    break
                if part:
                    stage = (
                        json.loads(result.read_text())["stage"] if result.exists() else "meshing"
                    )
                    part.update(
                        STAGES[stage],
                        stage,
                        elapsed_s=round(elapsed, 2),
                        rss_mib=rss >> 20,
                    )
                time.sleep(0.1)
        row = json.loads(result.read_text()) if result.exists() else {}
        if limit:
            row.update(status=limit)
        elif process.returncode:
            lines = log.read_text(encoding="utf-8", errors="replace").strip().splitlines()
            row.update(
                status="worker_error",
                exit_code=process.returncode,
                reason=(lines[-1] if lines else "Native worker exited").replace(
                    str(Path.home()),
                    "<home>",
                ),
            )
        return row


def _summary(runs: list[dict], count: int) -> list[dict]:
    fastest = []
    for fmt, route in sorted({(r["format"], r["route"]) for r in runs}):
        rows = [r for r in runs if (r["format"], r["route"]) == (fmt, route)]
        candidates = []
        for size in {r["size_mm"] for r in rows}:
            settings = [r for r in rows if r["size_mm"] == size]
            if len(settings) == count and all(r["status"] == "ok" for r in settings):
                seconds = statistics.median(r["mesh_assembly_solve_seconds"] for r in settings)
                candidates.append((seconds, size))
        best = min(candidates) if candidates else (None, None)
        fastest.append({
            "format": fmt,
            "route": route,
            "median_seconds": best[0],
            "size_mm": best[1],
        })
    return fastest


def _inputs(corpus: ModuleType) -> dict:
    inputs = {}
    manifest = (FOLDER / "SHA256SUMS").read_text().splitlines()
    for entry in manifest:
        digest, name = entry.split()
        path = FOLDER / name
        cad = corpus._inspect(path)  # ruff: ignore[private-member-access] - share corpus eligibility checks.
        if (
            benchmark._digest(path) != digest  # ruff: ignore[private-member-access] - shared fingerprint.
            or not cad["eligible"]
            or abs(cad["occ_signed_volumes_mm3"][0] - 36) > 36 * VOLUME_LIMIT
        ):
            msg = "Expected the pinned, closed 36 mm³ tetrahedron"
            raise ValueError(msg)
        inputs[name] = {"sha256": digest, **cad}
    return inputs


def _study_inputs(corpus: ModuleType, formats: list[str]) -> dict:
    inputs = _inputs(corpus) if any(not fmt.startswith("frustum-") for fmt in formats) else {}
    if "frustum-step" in formats:
        path = benchmark.CAD / "frustum/frustum.step"
        digest = benchmark._digest(path)  # ruff: ignore[private-member-access] - shared fingerprint.
        if digest != "1c180a3e32c522108eb7330bf4b7660599e1ebe506834c93ced6cc86cc054b7a":
            msg = "Unexpected rotated frustum"
            raise ValueError(msg)
        inputs[path.name] = {"sha256": digest, **corpus._inspect(path)}  # ruff: ignore[private-member-access] - shared CAD inventory.
    if any(fmt.startswith("frustum-iges") for fmt in formats):
        path = benchmark.CAD / "frustum/frustum.iges"
        digest = benchmark._digest(path)  # ruff: ignore[private-member-access] - shared fixture hash.
        cad = corpus._inspect(path)  # ruff: ignore[private-member-access] - shared inventory.
        if (
            digest != "2a022d2b0c2b7795ce2490d1f6adee6061a41fd3b1db0a99f9ddf23d83bbb79e"
            or not cad["eligible"]
        ):
            msg = "Unexpected IGES frustum"
            raise ValueError(msg)
        inputs[path.name] = {"sha256": digest, **cad}
    return inputs


def main() -> None:
    """Run each format, spacing and route in serial fresh processes and keep failures."""
    if sys.argv[1:2] == ["_worker"]:
        _worker(sys.argv[2], sys.argv[3], float(sys.argv[4]), Path(sys.argv[5]))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--format",
        nargs="+",
        choices=("step", "iges", "frustum-step", "frustum-iges", "frustum-iges-raw"),
        default=["step", "iges"],
    )
    parser.add_argument(
        "--route",
        nargs="+",
        choices=(*ROUTES, "mapped", "mapped-tet10", "polyhedral-tet10", "gmsh-delaunay-tet10"),
        default=ROUTES,
    )
    parser.add_argument("--divisions", nargs="+", type=int, choices=DIVISIONS, default=DIVISIONS)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    args.output.parent.mkdir(exist_ok=True, parents=True)
    corpus = importlib.import_module("tools.cad_corpus")
    config = benchmark._configuration()  # ruff: ignore[private-member-access] - share provenance with all CAD studies.
    config.pop("gmsh_sweep")
    config["gmsh_algorithm_3d"].pop("gmsh-sweep")
    config["script_sha256"] = {
        str(path.relative_to(benchmark.ROOT).as_posix()): benchmark._digest(path)  # ruff: ignore[private-member-access] - shared fingerprint.
        for path in (
            Path(__file__).resolve(),
            Path(benchmark.__file__),
            Path(corpus.__file__),
            benchmark.CAD / "metrics.py",
            benchmark.ROOT / "tools/performance_worker.py",
            SOLVER / "cad_tube_quadratic.py",
            SOLVER / "convergence.py",
            SOLVER / "solver_checks.py",
            SOLVER / "cad_tetrahedron.py",
        )
    }
    if "gmsh-delaunay-tet10" in args.route:
        config["gmsh_algorithm_3d"]["gmsh-delaunay-tet10"] = 1
    inputs = _study_inputs(corpus, args.format)
    if "frustum-iges-raw" in args.format and any(
        route.partition("-tet")[0] in {"mapped", "polyhedral"} for route in args.route
    ):
        parser.error("The raw IGES control uses Gmsh with sewing disabled")
    runs = []
    output = {
        "configuration": config,
        "inputs": inputs,
        "settings": {
            "formats": args.format,
            "routes": args.route,
            "size_divisions_of_6mm": args.divisions,
            "repeats": args.repeats,
            "worker_time_seconds": TIMEOUT,
            "worker_rss_bytes": RSS_LIMIT,
            "tetrahedron_budget": MAX_TETS,
            "relative_volume_limit": VOLUME_LIMIT,
            "sampled_distance_limit_mm": DISTANCE_MM,
            "relative_l2_limit": RELATIVE_L2,
            "relative_energy_limit": RELATIVE_ENERGY,
        },
        "runs": runs,
    }
    cases = {}
    for rep, n, suffix in itertools.product(range(args.repeats), args.divisions, args.format):
        rotation = rep % len(args.route)
        for route in [*args.route[rotation:], *args.route[:rotation]]:
            cases[f"{suffix} {route} {n} repeat {rep + 1}"] = (suffix, route, n, rep + 1)
    progress = contextlib.nullcontext()
    if os.getenv("PUEUE_WORKER_ID"):
        from pueue_progress import Job  # ruff: ignore[import-outside-top-level] - only queue hosts need this module.

        progress = Job(parts=list(cases))
    _save(args.output, output)
    with progress as job:
        for label, (suffix, route, n, repeat) in cases.items():
            size = 6 / n
            with job.part(label) if job else contextlib.nullcontext() as part:
                record = _run(route, suffix, size, part)
            runs.append({
                "format": suffix,
                "route": route,
                "size_mm": size,
                "repeat": repeat,
                **record,
            })
            _save(args.output, output)
            if job:
                job.result(
                    label,
                    accepted=int(record["status"] == "ok"),
                    tetrahedra=record.get("tetrahedra", 0),
                )
    output["fastest_tested_at_matched_error"] = _summary(runs, args.repeats)
    _save(args.output, output)


if __name__ == "__main__":
    main()
