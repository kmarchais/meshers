# Copyright (c) 2026 Kevin Marchais

"""Record Delaunay queries in a scratch build and attach exact signs for CUDA replay."""

import struct
import sys
import tempfile
from pathlib import Path

from replay import determinant, inputs
from support import HERE, example, execute, part, phases, workspace

RECORD = struct.Struct("<B15d")


def capture(directory, job):
    with tempfile.TemporaryDirectory() as temp:
        stage = Path(temp)
        core = workspace(stage)
        parallel = core / "src/delaunay/parallel.rs"
        decl = "use robust::{Coord3D, insphere, orient3d};"
        text = parallel.read_text()
        assert text.count(decl) == 1
        parallel.write_text(text.replace(decl, (HERE / "trace.rs").read_text()))
        with part(job, "compile") as step:
            if step:
                step.update(0, "Build instrumented insertion loop")
            binary = example(stage, HERE / "sites.rs")
        for shape in ("schwarz", "gyroid"):
            with part(job, shape) as step:
                with (stage / "queries").open("wb") as stream:
                    execute(
                        [binary, shape],
                        stdout=stream,
                        check=True,
                    )
                write_cases(directory, shape, (stage / "queries").read_bytes(), step)


def write_cases(directory, shape, data, step=None):
    outputs = [bytearray(), bytearray()]
    for idx, (mode, *values) in enumerate(RECORD.iter_unpack(data)):
        if step and idx % 4096 == 0:
            step.update(idx * RECORD.size / len(data), f"{shape} exact signs")
        assert all(v.is_integer() and abs(v) <= 2**53 for v in values)
        xyz = list(map(int, values))
        rows = [tuple(xyz[i + k] - xyz[12 + k] for k in range(3)) for i in range(0, 12, 3)]
        assert all(abs(v) <= 2**53 for row in rows for v in row)
        matrix = [(sum(v * v for v in row), *row) for row in rows] if mode else rows[:3]
        exact = determinant(matrix)
        outputs[mode].extend(struct.pack("<15db", *values, (exact > 0) - (exact < 0)))
    for kind, blob in zip(("orient", "sphere"), outputs, strict=True):
        assert blob
        sys.stdout.write(f"{shape} {kind} {len(blob) // RECORD.size}\n")
        (directory / f"{shape}-{kind}.bin").write_bytes(blob)


def main():
    directory = Path(sys.argv[1]).resolve()
    directory.mkdir(exist_ok=True, parents=True)
    with phases(compile=6, schwarz=3, gyroid=3, controls=1) as job:
        capture(directory, job)
        with part(job, "controls") as step:
            data = b"".join(
                RECORD.pack(mode, *(v for p in [*points, x] for v in p))
                for points, x in inputs()
                for mode in (0, 1)
            )
            write_cases(directory, "controls", data, step)


if __name__ == "__main__":
    main()
