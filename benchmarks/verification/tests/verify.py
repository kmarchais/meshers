# Copyright (c) 2026 Kevin Marchais

"""Run source-linked contracts, Rust fixtures, and kernel-checked rounding bounds."""

import argparse
import sys
import tempfile
from pathlib import Path

import bounds
import replay
import tet10
import topology
from support import ROOT, execute, part, phases


def fixtures(workers, step):
    for index, (package, target) in enumerate([
        ("meshers-core", ["--lib"]),
        ("meshers-core", ["--example", "schwarz_delaunay"]),
        ("meshers-io", ["--lib"]),
    ]):
        if step:
            step.update(index / 3, f"{package} {target[-1]}")
        execute(
            [
                "cargo",
                "test",
                "--locked",
                "-j",
                str(workers),
                "-p",
                package,
                *target,
                "--",
                f"--test-threads={workers}",
            ],
            cwd=ROOT,
            check=True,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    with phases(contracts=1, tet10=2, fixtures=6, bounds=8) as job:
        with part(job, "contracts") as step:
            if step:
                step.update(0, "Check source and Verus contracts")
            replay.main()
            topology.main()
        with part(job, "tet10") as step:
            if step:
                step.update(0, "Tet10 controls and periodic gyroid")
            tet10.main()
        with part(job, "fixtures") as step:
            fixtures(args.workers, step)
        with part(job, "bounds") as step, tempfile.TemporaryDirectory() as temp:
            bounds.check(Path(temp), args.workers, step)
    sys.stdout.write("Verification suite passed.\n")


if __name__ == "__main__":
    main()
