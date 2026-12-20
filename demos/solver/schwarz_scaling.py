# Copyright (c) 2026 Kevin Marchais

"""Scale periodic Tet4 inputs without changing the resolution of each period."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import sys
import time
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import psutil
from periodic_geometry import BASELINE
from release_wheel_comparison import generate, hardware_snapshot
from scipy.spatial import cKDTree

if TYPE_CHECKING:
    from collections.abc import Callable

    import meshers

ROOT = Path(__file__).resolve().parents[2]
SEED = 3179
WORKERS = 4
REPEATS = 3
VOLUME_TOLERANCE = 1e-9


def _write_pairs(
    mesh: meshers.Mesh,
    tiles: np.ndarray,
    ids: np.ndarray,
    points: np.ndarray,
    folder: Path,
) -> list[int]:
    n = int(tiles.max()) + 1
    counts = []
    for axis in range(3):
        outer = np.unique(
            np.vstack([
                m[mesh.periodic_pairs[axis][:, 0]]
                for t, m in zip(tiles, ids, strict=True)
                if t[axis] == 0
            ]),
        )
        plus = outer.copy()
        pairs = mesh.periodic_pairs[axis]
        for t in tiles[tiles[:, axis] == 0]:
            other = t.copy()
            other[axis] = n - 1
            lo = ids[np.ravel_multi_index(t, (n,) * 3), pairs[:, 0]]
            hi = ids[np.ravel_multi_index(other, (n,) * 3), pairs[:, 1]]
            plus[np.searchsorted(outer, lo)] = hi
        np.testing.assert_allclose(
            points[plus] - points[outer],
            np.broadcast_to(n * np.eye(3)[axis], (len(outer), 3)),
            atol=1e-12,
            rtol=0.0,
        )
        np.testing.assert_array_equal(
            np.sort(plus),
            np.flatnonzero(np.isclose(points[:, axis], n - 0.5, atol=1e-12, rtol=0.0)),
        )
        np.testing.assert_array_equal(
            outer,
            np.flatnonzero(np.isclose(points[:, axis], -0.5, atol=1e-12, rtol=0.0)),
        )
        counts.append(len(outer))
        np.column_stack((outer, plus)).astype("<u8").tofile(folder / f"pairs{axis}.bin")
    return counts


def tile(mesh: meshers.Mesh, n: int, folder: Path) -> dict:
    """Identify periodic nodes by original pair IDs and lattice translations.

    Returns:
        Node and periodic pair counts, and the number of periods per axis.
    """
    p = mesh.points
    base = np.arange(len(p))
    high = np.zeros_like(p, dtype=np.int64)
    for axis, pairs in enumerate(mesh.periodic_pairs):
        mapping = np.arange(len(p))
        mapping[pairs[:, 1]] = pairs[:, 0]
        base = mapping[base]
        high[pairs[:, 1], axis] = 1
    np.testing.assert_allclose(p[base] + high, p, atol=1e-12, rtol=0.0)
    tiles = np.array(list(itertools.product(range(n), repeat=3)))
    shifts = tiles[:, None, :] + high
    keys = np.ravel_multi_index(shifts.transpose(2, 0, 1), (n + 1,) * 3) * len(p) + base
    _, first, ids = np.unique(keys, return_index=True, return_inverse=True)
    ids = ids.reshape(keys.shape)
    points = (p + tiles[:, None, :]).reshape(-1, 3)[first]
    np.testing.assert_allclose(points[ids], p + tiles[:, None, :], atol=1e-12, rtol=0.0)
    counts = _write_pairs(mesh, tiles, ids, points, folder)
    points.astype("<f8").tofile(folder / "points.bin")
    return _write_domain(mesh, tiles, ids, points, folder) | {"periods": n, "pairs": counts}


def _write_domain(
    mesh: meshers.Mesh,
    tiles: np.ndarray,
    ids: np.ndarray,
    points: np.ndarray,
    folder: Path,
) -> dict:
    n = int(tiles.max()) + 1
    skins = []
    tags = []
    with (folder / "tets.bin").open("wb") as stream:
        for t, m in zip(tiles, ids, strict=True):
            m[mesh.tetrahedra].astype("<u8").tofile(stream)
            exposed = np.r_[True, np.column_stack((t == 0, t == n - 1)).ravel()]
            keep = exposed[mesh.boundary_tags]
            skins.append(m[mesh.surface[keep]])
            tags.append(mesh.boundary_tags[keep])
    np.vstack(skins).astype("<u8").tofile(folder / "skin.bin")
    np.concatenate(tags).tofile(folder / "tags.bin")
    return {"nodes": len(points)}


def digest(path: Path) -> str:
    """Return a SHA-256 digest of one array."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(folder: Path, case: str, n: int) -> dict:
    """Generate a periodic input and shared point-location hints.

    Returns:
        Configuration, timings and input fingerprints.
    """
    folder.mkdir(exist_ok=True, parents=True)
    baseline = json.loads(BASELINE.read_bytes())
    cfg = dict(baseline["routes"][case]["config"])
    if case == "schwarz_native":
        cfg.update(cells=24, max_length=0.032, adapt_tolerance=0.0003)
    start = time.perf_counter()
    mesh = generate(case, cfg, baseline["limits"])
    generated = time.perf_counter()
    result = tile(mesh, n, folder)
    tiled = time.perf_counter()
    order = np.random.default_rng(SEED).permutation(result["nodes"])
    order.astype("<u8").tofile(folder / "order.bin")
    p = np.fromfile(folder / "points.bin", dtype="<f8").reshape(-1, 3)[order]
    width = min(2048, max(128, len(p) // 512))
    hints = np.zeros(len(p), dtype="<u8")
    prefix = 1
    while prefix + width < len(p):
        block = slice(prefix + width, 2 * prefix + width)
        hints[block] = cKDTree(p[:prefix]).query(p[block], workers=WORKERS)[1]
        prefix *= 2
    hints.tofile(folder / "hints.bin")
    result.update(
        case=case,
        config=cfg,
        width=width,
        native_cell_seconds=generated - start,
        join_and_write_seconds=tiled - generated,
        hints_seconds=time.perf_counter() - tiled,
        inputs={
            name: digest(folder / name)
            for name in [
                "points.bin",
                "tets.bin",
                "skin.bin",
                "tags.bin",
                "pairs0.bin",
                "pairs1.bin",
                "pairs2.bin",
                "order.bin",
                "hints.bin",
            ]
        },
    )
    return result


def trial(folder: Path, mode: str, width: int, *, audit: bool) -> dict:
    """Run the release executable.

    Returns:
        Timed stages and independent digests of the ordered arrays.

    Raises:
        RuntimeError: Meshing or verification failed.
    """
    if mode == "serial":
        backend, workers = "cpu", 1
    elif mode == "parallel":
        backend, workers = "cpu", WORKERS
    elif mode.startswith("parallel") and mode[8:].isdigit():
        backend, workers = "cpu", int(mode[8:])
    else:
        backend, workers = mode, WORKERS
    exe = "resident.exe" if sys.platform == "win32" else "resident"
    cmd = [
        str(ROOT / "target" / "release" / exe),
        str(folder),
        backend,
        str(workers),
        str(width),
        "audit" if audit else "skip",
    ]
    peak = 0
    start = time.perf_counter()
    log = folder / "trial.json"
    with log.open("wb") as stream, psutil.Popen(cmd, stdout=stream) as child:
        while child.poll() is None:
            try:
                info = child.memory_info()
                peak = max(peak, getattr(info, "peak_wset", info.rss))
            except psutil.NoSuchProcess:
                break
            time.sleep(0.025)
        if child.wait():
            msg = f"{mode} pass failed with code {child.returncode}"
            raise RuntimeError(msg)
    elapsed = time.perf_counter() - start
    result = json.loads(log.read_bytes())
    result.update(process_seconds=elapsed, peak_bytes=peak)
    if mode != "native":
        result.update(
            mode=mode,
            hull_sha256=digest(folder / "hull.bin"),
            output_sha256=digest(folder / "out.bin"),
        )
    return result


def _oriented(triangles: np.ndarray) -> np.ndarray:
    start = np.argmin(triangles, axis=1)
    columns = (start[:, None] + np.arange(3)) % 3
    rows = np.take_along_axis(triangles, columns, axis=1)
    return rows[np.lexsort(rows.T)]


def _check_caps(folder: Path, n: int) -> None:
    points = np.fromfile(folder / "points.bin", dtype="<f8").reshape(-1, 3)
    skin = np.fromfile(folder / "skin.bin", dtype="<u8").reshape(-1, 3)
    tags = np.fromfile(folder / "tags.bin", dtype=np.uint8)
    np.testing.assert_array_equal(np.unique(tags), np.arange(7))
    for axis in range(3):
        pairs = np.fromfile(folder / f"pairs{axis}.bin", dtype="<u8").reshape(-1, 2)
        mapping = np.full(len(points), -1)
        mapping[pairs[:, 0]] = pairs[:, 1]
        low = skin[tags == 2 * axis + 1]
        high = skin[tags == 2 * axis + 2]
        np.testing.assert_allclose(points[low, axis], -0.5, atol=1e-12, rtol=0.0)
        np.testing.assert_allclose(points[high, axis], n - 0.5, atol=1e-12, rtol=0.0)
        # Opposite caps have opposite outward normals.
        np.testing.assert_array_equal(_oriented(mapping[low]), _oriented(high[:, ::-1]))


def compare(
    folder: Path,
    case: str,
    n: int,
    progress: Callable[[float, str], None] = lambda _fraction, _label: None,
    modes: list[str] | None = None,
) -> None:
    """Warm each method once. Reverse the order on alternate rounds.

    Raises:
        ValueError: Different ordered connectivity, failed quality or volume gate.
    """
    progress(0.0, "native cell and seams")
    record = prepare(folder, case, n)
    width = record["width"]
    cuda_wave = min(65536, max(4096, record["nodes"] // 16))
    native = trial(folder, "native", width, audit=True)
    record.update(native=native, cuda_wave=cuda_wave, hardware=hardware_snapshot(), runs=[])
    active_modes = (
        list(modes) if modes is not None else ["serial", "parallel", "parallel16", "cuda"]
    )
    reference = None
    reference_hull_faces = None
    total_steps = len(active_modes) * (REPEATS + 1)
    for repeat in range(REPEATS + 1):
        for j, mode in enumerate(active_modes):
            progress(
                0.08 + 0.92 * (len(active_modes) * repeat + j) / total_steps,
                f"{mode} round {repeat}",
            )
            resident = mode in {"cuda", "cuda-regions"}
            run_width = cuda_wave if resident else width
            result = trial(folder, mode, run_width, audit=(repeat == 0 or resident))
            result.update(repeat=repeat)
            record["runs"].append(result)
            (folder / "results.json").write_text(
                json.dumps(record, indent=2, allow_nan=False) + "\n",
            )
            if not resident:
                fingerprint = (result["hull_sha256"], result["output_sha256"])
                if reference is None:
                    reference = fingerprint
                if reference != fingerprint:
                    msg = "Delaunay connectivity mismatch"
                    raise ValueError(msg)
            if result.get("hull_faces") is not None:
                if reference_hull_faces is None:
                    reference_hull_faces = result["hull_faces"]
                elif result["hull_faces"] != reference_hull_faces:
                    msg = "convex hull boundary triangle count mismatch"
                    raise ValueError(msg)
            metrics = result["metrics"]
            if metrics and (
                metrics["boundary"] != native["boundary"]
                or metrics["below02"] != 0
                or metrics["min"] + 1e-12 < native["min"]
                or abs(metrics["volume"] / native["volume"] - 1) > VOLUME_TOLERANCE
            ):
                msg = "minimum quality, boundary or volume regression"
                raise ValueError(msg)
        active_modes.reverse()
    _check_caps(folder, n)
    progress(1.0, "verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("case", choices=("schwarz_native", "gyroid_adaptive"))
    parser.add_argument("n", type=int, choices=(1, 2, 3, 4))
    parser.add_argument(
        "--modes",
        default="serial,parallel,parallel16,cuda",
        help="Comma-separated modes (e.g. parallel16,cuda,cuda-regions)",
    )
    args = parser.parse_args()
    compare(args.folder, args.case, args.n, modes=args.modes.split(","))
    sys.stdout.write("Verified all runs.\n")
