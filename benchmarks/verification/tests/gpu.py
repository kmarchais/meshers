# Copyright (c) 2026 Kevin Marchais

"""Compile and replay both CUDA paths. Run in a CUDA developer environment."""

import argparse
import json
import statistics
import sys
import tempfile
from hashlib import sha256
from pathlib import Path

from replay import predicates
from support import HERE, execute, part, phases


def measure(binary, cases, shape, kind):
    path = cases / f"{shape}-{kind}.bin"
    timed = shape != "controls"
    result = execute(
        [str(binary), path, str(int(kind == "sphere")), str(int(timed))],
        check=True,
        stdout=-1,
        text=True,
    )
    header, *pairs = result.stdout.splitlines()
    fields = header.split()
    row = {
        k: float(v) if k.endswith("_us") else int(v)
        for k, v in zip(fields[::2], fields[1::2], strict=True)
    }
    row["sha256"] = sha256(path.read_bytes()).hexdigest()
    assert row["queries"] > row["deferred"]
    assert row["fast"] > 0
    assert row["differences"] == 0, (path, row["differences"])
    assert row["queries"] * 121 == path.stat().st_size
    if timed:
        assert len(pairs) == 16
        times = [list(map(float, s.split()[1:])) for s in pairs]
        baseline, mixed = zip(*times, strict=True)
        row.update(
            pairs_us=times,
            fp64_us=statistics.median(baseline),
            mixed_us=statistics.median(mixed),
        )
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--arch", default="sm_120")
    parser.add_argument("--uniform", action="store_true", help="use one in-sphere error bound")
    args = parser.parse_args()
    flags = ["-O3", "-std=c++20", "--fmad=false", "--ftz=false", f"-arch={args.arch}"]
    if args.uniform:
        flags.append("-DUNIFORM_LIMIT")
    report = {"flags": flags, "cases": {}}
    with phases(build=4, replay=2) as job, tempfile.TemporaryDirectory() as temp:
        binary = Path(temp) / ("bench.exe" if sys.platform == "win32" else "bench")
        with part(job, "build") as step:
            if step:
                step.update(0, "Compiling CUDA filters")
            src = Path(temp) / "bench.cu"
            src.write_text((HERE / "bench.cu").read_text().replace("// PREDICATES", predicates()))
            execute(["nvcc", *flags, src, "-o", binary], cwd=temp, check=True)
        with part(job, "replay") as step:
            for index, shape in enumerate(("controls", "schwarz", "gyroid")):
                for offset, kind in enumerate(("orient", "sphere")):
                    name = f"{shape}-{kind}"
                    if step:
                        step.update((2 * index + offset) / 6, name)
                    row = measure(binary, args.cases, shape, kind)
                    report["cases"][name] = row
                    stats = {k: v for k, v in row.items() if k not in {"pairs_us", "sha256"}}
                    if job:
                        job.result(name, **stats)
                    else:
                        sys.stdout.write(f"{name} {stats}\n")
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
