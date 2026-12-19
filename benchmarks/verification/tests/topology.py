# Copyright (c) 2026 Kevin Marchais

"""Bind Verus contracts to the current Meshers function bodies."""

import sys
import tempfile
from pathlib import Path

from support import CORE, HERE, ROOT, execute, function


def contracts():
    lib = (CORE / "lib.rs").read_text()
    delaunay = (CORE / "delaunay.rs").read_text()
    abaqus = (ROOT / "crates/meshers-io/src/abaqus.rs").read_text()
    source = (HERE / "topology.rs.in").read_text()
    for module, name, signature in [
        (lib, "tet_faces", "fn tet_faces(t: &Tet) -> [[usize; 3]; 4]"),
        (lib, "face_parity", "fn face_parity(f: [usize; 3]) -> u8"),
        (delaunay, "faces", "fn faces([a, b, c, d]: Tet) -> [Face; 4]"),
    ]:
        header, brace, tail = function(module, name).partition("{")
        if header.strip() != signature:
            msg = f"Check contract signature for {name}"
            raise RuntimeError(msg)
        source = source.replace(f"@{name}@", brace + tail)
    table = abaqus.split("const FACE_WITHOUT: [u8; 4] = ")[1].split(";")[0]
    if "FACE_WITHOUT[*without]" not in abaqus:
        msg = "Check Abaqus face lookup"
        raise RuntimeError(msg)
    return source.replace("@table@", table)


def main():
    source = contracts()
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "topology.rs"
        command = ["verus", "--num-threads", "1", path]
        path.write_text(source)
        execute([*command, "--compile", "-o", Path(temp) / "test"], check=True)
        for before, after in [
            ("[t[1], t[2], t[3]]", "[t[2], t[1], t[3]]"),
            ("[a, c, b]", "[a, b, c]"),
            (" % 2", " % 1"),
            ("[3, 4, 2, 1]", "[4, 3, 2, 1]"),
        ]:
            assert source.count(before) == 1
            path.write_text(source.replace(before, after))
            failure = execute(command, text=True, capture_output=True, check=False)
            if not failure.returncode or "postcondition not satisfied" not in failure.stderr:
                msg = f"Unexpected control for {before}: {failure.stderr}"
                raise RuntimeError(msg)
            sys.stdout.write(f"Verus rejected mutation of {before}\n")


if __name__ == "__main__":
    main()
