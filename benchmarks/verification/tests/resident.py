# Copyright (c) 2026 Kevin Marchais

"""Pair two CUDA builds on existing Schwarz study fixtures, in fresh processes."""

import argparse
import hashlib
import json
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import psutil
from support import part, phases


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_pairs(folder, periods):
    points = np.fromfile(folder / "points.bin", "<f8").reshape(-1, 3)
    skin = np.fromfile(folder / "skin.bin", "<u8").reshape(-1, 3)
    tags = np.fromfile(folder / "tags.bin", "u1")
    np.testing.assert_array_equal(np.unique(tags), np.arange(7))
    for axis in range(3):
        pairs = np.fromfile(folder / f"pairs{axis}.bin", "<u8").reshape(-1, 2)
        low, high = pairs.T
        offset = np.eye(3)[axis] * periods
        np.testing.assert_allclose(points[low] + offset, points[high], rtol=0, atol=1e-12)
        mapping = dict(pairs.tolist())
        below = skin[tags == axis * 2 + 1]
        above = skin[tags == axis * 2 + 2]
        assert len(below) == len(above) > 0
        assert set(below.flat) == set(low)
        assert set(above.flat) == set(high)
        assert {cyclic([mapping[i] for i in f]) for f in below} == {cyclic(f[::-1]) for f in above}


def cyclic(face):
    a, b, c = face
    return min((a, b, c), (b, c, a), (c, a, b))


def trial(exe, folder, wave, mode="cuda-regions"):
    start = time.perf_counter()
    peak = 0
    with (
        (folder / "trial.json").open("wb") as stream,
        psutil.Popen(
            [str(exe), str(folder), mode, "4", str(wave), "audit"],
            stdout=stream,
        ) as child,
    ):
        while child.poll() is None:
            try:
                info = child.memory_info()
                peak = max(peak, getattr(info, "peak_wset", info.rss))
            except psutil.NoSuchProcess:
                break
            time.sleep(0.01)
        if child.wait():
            msg = f"Resident audit failed with {child.returncode}"
            raise RuntimeError(msg)
    row = json.loads((folder / "trial.json").read_bytes())
    if mode == "native":
        return row
    row.update(process_seconds=time.perf_counter() - start, peak_bytes=peak)
    deferred = row["gpu"]["report"]["cpu_fallback"]
    row["repair_threads"] = 4 if deferred > 32 else int(deferred > 0)
    row["output"] = digest(folder / "out.bin")
    return row


def compare(src, folder, builds, step, pairs):
    output = folder.parent / f"{src.name}.json"
    fixture = json.loads((src / "results.json").read_text())
    for name, fingerprint in fixture["inputs"].items():
        assert Path(name).name == name
        shutil.copyfile(src / name, folder / name)
        assert digest(folder / name) == fingerprint
    check_pairs(folder, fixture["periods"])
    wave = min(65536, max(4096, fixture["nodes"] // 16))
    native = trial(builds["fp64"], folder, wave, "native")
    summary = {k: fixture[k] for k in ("nodes", "periods", "pairs", "case", "config", "inputs")}
    summary.update(native=native, wave=wave, runs=[])
    hull_faces = None
    for i in range(pairs + 1):
        for j, variant in enumerate(reversed(builds) if i % 2 else builds):
            if step:
                step.update((i * 2 + j) / (2 * pairs + 2), f"{variant} pair {i}/{pairs}")
            row = trial(builds[variant], folder, wave)
            row.update(variant=variant, repeat=i)
            summary["runs"].append(row)
            output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
            m = row["metrics"]
            assert row["gpu"]["report"]["gpu_committed"] > 0
            assert row["selector_reference_seconds"] is not None
            if hull_faces is None:
                hull_faces = row["hull_faces"]
            assert row["hull_faces"] == hull_faces
            assert m["boundary"] == native["boundary"]
            assert m["below02"] == 0
            assert m["min"] + 1e-12 >= native["min"]
            assert abs(m["volume"] / native["volume"] - 1) <= 1e-9
            sys.stdout.write(f"{src.name} {i} {variant} {row['pass']:.5f} s\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("builds", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("fixtures", type=Path, nargs="+")
    parser.add_argument("--pairs", type=int, default=6)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    builds = {key: args.builds / key / "resident.exe" for key in ("fp64", "mixed")}
    assert digest(builds["fp64"]) == digest(builds["mixed"])
    assert len({digest(path.with_name("cavities.dll")) for path in builds.values()}) == 2
    weights = {p.name: (p / "points.bin").stat().st_size for p in args.fixtures}
    with phases(**weights) as job:
        for src in args.fixtures:
            with tempfile.TemporaryDirectory(dir=args.output) as tmp, part(job, src.name) as step:
                compare(src, Path(tmp), builds, step, args.pairs)


if __name__ == "__main__":
    main()
