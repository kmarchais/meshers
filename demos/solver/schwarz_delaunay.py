# Copyright (c) 2026 Kevin Marchais

"""Run one Schwarz P candidate from generation through Fedoo readback."""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import sys
import time
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import psutil
import pyvista as pv
import schwarz_workflow as study
from commands import run_command
from scipy.spatial import cKDTree

if TYPE_CHECKING:
    from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parents[2]
WORKERS = 4
LAG = 4 * WORKERS
MAX_POINTS = 250_000
SEED = 3179
WEAK = 0.2


def permutation(n: int) -> NDArray[np.int64]:
    """Shuffle the insertion order independently of solver numbering.

    Returns:
        Solver point IDs in insertion order.
    """
    order = np.arange(n, dtype=np.int64)
    state = SEED
    for i in range(n - 1, 0, -1):
        state = (state * 6364136223846793005 + 1) % (1 << 64)
        j = (state >> 32) % (i + 1)
        order[i], order[j] = order[j], order[i]
    return order


def cpu_hints(points: NDArray[np.float64]) -> NDArray[np.uint32]:
    """Find a nearby inserted vertex in each power-of-two prefix.

    Returns:
        One search hint per point.
    """
    hints = np.zeros(len(points), dtype=np.uint32)
    prefix = 1
    while prefix + LAG < len(points):
        block = slice(prefix + LAG, 2 * prefix + LAG)
        hints[block] = cKDTree(points[:prefix]).query(points[block], workers=WORKERS)[1]
        prefix *= 2
    return hints


def gpu_hints(points: NDArray[np.float64], library: Path) -> NDArray[np.uint32]:
    """Compute vertex hints for the CPU point-location walk.

    Returns:
        One previous vertex index per site.

    Raises:
        ValueError: Invalid point array.
        RuntimeError: CUDA allocation, launch or transfer failed.
    """
    xyz_width = 3
    if points.shape[1:] != (xyz_width,) or not 1 <= len(points) <= MAX_POINTS:
        msg = "Expected between 1 and 250000 xyz points"
        raise ValueError(msg)
    search = ctypes.CDLL(str(library.resolve())).search_hints
    search.argtypes = [
        np.ctypeslib.ndpointer(np.float64, ndim=2, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        ctypes.c_int,
        np.ctypeslib.ndpointer(np.uint32, ndim=1, flags="C_CONTIGUOUS"),
    ]
    search.restype = ctypes.c_int
    hints = np.empty(len(points), dtype=np.uint32)
    status = search(points, len(points), LAG, hints)
    if status:
        msg = f"CUDA search failed with runtime code {status}"
        raise RuntimeError(msg)
    return hints


def remesh(folder: Path, mode: str, library: Path) -> dict:
    """Time the complete Rust pass and any external hint generation.

    Returns:
        Timings and replacement counts.
    """
    exe = ROOT / "target/release/examples/schwarz_delaunay"
    args = [str(folder), str(1 if mode == "serial" else WORKERS)]
    tick = time.perf_counter()
    if mode in {"tree", "cuda"}:
        points = np.fromfile(folder / "points.bin", dtype="<f8").reshape(-1, 3)
        order = np.fromfile(folder / "order.bin", dtype="<i8")
        sites = np.ascontiguousarray(points[order])
        hints = cpu_hints(sites) if mode == "tree" else gpu_hints(sites, library)
        hints.astype("<u8").tofile(folder / "hints.bin")
        args.append("hints")
    prepared = time.perf_counter()
    info = json.loads(run_command(exe, *args, stdout_encoding="utf-8").stdout)
    info.update(hint_seconds=prepared - tick, adapter_seconds=time.perf_counter() - tick)
    return info


def oriented(faces: NDArray[np.int64]) -> NDArray[np.int64]:
    """Canonical cyclic rotations preserve the orientation of each triangle.

    Returns:
        Sorted triangles starting at their lowest point ID.
    """
    indices = (np.argmin(faces, axis=1)[:, None] + np.arange(3)) % 3
    canonical = np.take_along_axis(faces, indices, axis=1)
    return canonical[np.lexsort(canonical.T)]


def _workflow(
    folder: Path,
    library: Path,
    row: dict,
    baseline: dict,
    start: float,
) -> None:
    mode = row["mode"]
    mesh = study.generate("schwarz_native", row["config"], baseline["limits"])
    row["native_seconds"] = time.perf_counter() - start
    np.asarray(mesh.points, dtype="<f8").tofile(folder / "points.bin")
    np.asarray(mesh.tetrahedra, dtype="<i8").tofile(folder / "tets.bin")
    permutation(len(mesh.points)).astype("<u8").tofile(folder / "order.bin")
    if mode != "native":
        row["pass"] = remesh(folder, mode, library)
        cells = np.fromfile(folder / "out.bin", dtype="<i8").reshape(-1, 4)
        np.testing.assert_array_equal(np.unique(cells), np.arange(len(mesh.points)))
        mesh = replace(mesh, tetrahedra=cells, diagnostics={})
    path = folder / "volume.vtkhdf"
    mesh.write_vtkhdf(path)
    grid = study.read_volume(path)
    row["generation_and_io_seconds"] = time.perf_counter() - start
    for axis, pairs in enumerate(mesh.periodic_pairs):
        np.testing.assert_array_equal(grid.field_data[f"PeriodicPairs{axis}"], pairs)
    np.testing.assert_array_equal(grid.points, mesh.points)
    np.testing.assert_array_equal(grid.cells_dict[pv.CellType.TETRA], mesh.tetrahedra)
    skin_path = folder / "skin.vtkhdf"
    mesh.write_vtkhdf(skin_path, surface=True)
    surface = study.read_volume(skin_path)
    np.testing.assert_array_equal(surface.cell_data["BoundaryTag"], mesh.boundary_tags)
    np.testing.assert_array_equal(surface.cells_dict[pv.CellType.TRIANGLE], mesh.surface)
    row["skin_sha256"] = hashlib.sha256(
        mesh.surface.tobytes() + mesh.boundary_tags.tobytes(),
    ).hexdigest()
    q = grid.cell_data["MMGQuality"]
    row["quality"] = {
        "p01": float(np.quantile(q, 0.01)),
        "median": float(np.median(q)),
        "below02": int((q < WEAK).sum()),
    }
    tick = time.perf_counter()
    geo = study.audit(grid, "schwarz", baseline)
    row.update(
        geometry=geo,
        audit_seconds=time.perf_counter() - tick,
        status="geometry-rejected",
    )
    if geo["sampled_admission"]:
        exported = study.solver_input(grid, geo["minimum_quality"])
        np.testing.assert_array_equal(oriented(exported.surface), oriented(mesh.surface))
        for actual, expected in zip(exported.periodic_pairs, mesh.periodic_pairs, strict=True):
            np.testing.assert_array_equal(
                actual[actual[:, 0].argsort()],
                expected[expected[:, 0].argsort()],
            )
        study.solve_admitted(grid, geo, row)


def run(folder: Path, mode: str, library: Path) -> int:
    """Audit the exported mesh before handing it to the study solver.

    Returns:
        Zero only when the mesh passes both geometry and energy checks.
    """
    folder.mkdir(exist_ok=True, parents=True)
    study.vtkSMPTools.SetBackend("Sequential")
    baseline = json.loads(study.BASELINE.read_bytes())
    cfg = dict(baseline["routes"]["schwarz_native"]["config"])
    cfg.update(cells=24, max_length=0.032, adapt_tolerance=0.0003)
    row = {
        "mode": mode,
        "config": cfg,
        "hardware": study.hardware_snapshot(),
        "versions": {
            p: version(p) for p in ("meshers", "fedoo", "numpy", "scipy", "pyvista", "vtk")
        },
        "reference_sha256": study.digest(study.REFERENCE),
    }
    start = time.perf_counter()
    try:
        _workflow(folder, library, row, baseline, start)
    except Exception:
        row["status"] = "failed"
        raise
    finally:
        row["workflow_seconds"] = time.perf_counter() - start
        row["peak_bytes"] = getattr(psutil.Process().memory_info(), "peak_wset", None)
        (folder / "result.json").write_text(json.dumps(row, indent=2, allow_nan=False) + "\n")
        sys.stdout.write(f"{mode} {row['status']} {row['workflow_seconds']:.3f} s\n")
    return int(row["status"] != "within-reference-target")


def replay(folder: Path, library: Path) -> None:
    """Compare insertion on one frozen solver input without repeating the solve.

    Raises:
        ValueError: A pass changed the ordered output or did not replace any cells.
    """
    modes = ["serial", "parallel", "tree", "cuda"]
    records = []
    digest = None
    for repeat in range(6):
        for mode in modes:
            result = remesh(folder, mode, library)
            current = study.digest(folder / "out.bin")
            if not result["removed"] or (digest is not None and current != digest):
                msg = f"{mode} changed connectivity or did no work"
                raise ValueError(msg)
            digest = current
            records.append({"mode": mode, "repeat": repeat, **result})
            if mode == "tree" and repeat == 0:
                tree = np.fromfile(folder / "hints.bin", dtype="<i8")
            if mode == "cuda" and repeat == 0:
                cuda = np.fromfile(folder / "hints.bin", dtype="<i8")
                order = np.fromfile(folder / "order.bin", dtype="<i8")
                p = np.fromfile(folder / "points.bin", dtype="<f8").reshape(-1, 3)[order]
                np.testing.assert_allclose(
                    np.linalg.norm(p - p[tree], axis=1),
                    np.linalg.norm(p - p[cuda], axis=1),
                    rtol=1e-14,
                    atol=0.0,
                )
        modes.reverse()
    summary = {"hardware": study.hardware_snapshot(), "output_sha256": digest, "runs": records}
    (folder / "replay.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("mode", choices=("native", "serial", "parallel", "tree", "cuda", "replay"))
    parser.add_argument("--library", type=Path, default=ROOT / "target/schwarz/hints.dll")
    args = parser.parse_args()
    if args.mode == "replay":
        replay(args.folder, args.library)
    else:
        raise SystemExit(run(args.folder, args.mode, args.library))
