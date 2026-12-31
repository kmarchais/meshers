# Copyright (c) 2026 Kevin Marchais

"""Bind Verus contracts to the current Meshers function bodies."""

import sys
import tempfile
from hashlib import sha256
from pathlib import Path

from support import CORE, HERE, ROOT, execute, function


def boundary(lib):
    """Insert loop annotations into the Rust boundary scan.

    Returns:
        The Verus specification and annotated scan.

    Raises:
        RuntimeError: The code that prepares or sorts the faces changed.
    """
    code = function(lib, "boundary_checked")
    start = code.index("let mut surface")
    end = code.index("surface.sort_unstable();")
    # The standard iterator and sort calls sit outside the proof. Require
    # review if the source of the keys, grouping or output order changes.
    surrounding = function(lib, "face_key") + function(lib, "boundary") + code[:start] + code[end:]
    digest = sha256(surrounding.encode()).hexdigest()
    if digest != "05be22d3d4711db2b66c2d260f2db770f1225b893587a4ad7be5dccdcf53f438":
        msg = f"Review boundary sorting assumptions, digest {digest}"
        raise RuntimeError(msg)

    scan = code[start:end].strip()
    template, outer, inner, step = (HERE / "boundary.rs.in").read_text().split("// annotate\n")
    for annotation in (outer, inner):
        header = annotation.splitlines()[0]
        assert scan.count(header + " {") == 1
        scan = scan.replace(header + " {", annotation + " " * header.index("while") + "{")
    scan = scan.replace("        match j - i", step + "        match j - i")
    # Tag the two errors and give Verus the index of the invalid pair or triple.
    for tag, reason in enumerate(
        ["inconsistent orientation across a shared face", "nonmanifold tetrahedral face"],
        1,
    ):
        error = f'return Err("{reason}".into())'
        assert scan.count(error) == 1
        scan = scan.replace(error, f"{{ assert(!valid_at(faces@, i as int)); return Err({tag}) }}")
    return template.replace("@scan@", scan)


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
    return source.replace("@table@", table).replace("@boundary@", boundary(lib))


def check_boundary(temp):
    lib = (CORE / "lib.rs").read_text()
    helpers = ["tet_faces", "face_key", "face_parity", "boundary", "boundary_checked"]
    source = "\n".join([
        next(line for line in lib.splitlines() if line.startswith("pub type Tet = ")),
        *(function(lib, name) for name in helpers),
        (HERE / "boundary_check.rs").read_text(),
    ])
    binary = Path(temp) / ("boundary.exe" if sys.platform == "win32" else "boundary")
    execute(
        ["rustc", "--edition=2024", "-O", "-", "-o", binary],
        input=source,
        text=True,
        check=True,
    )
    execute([binary], check=True)


def main():
    source = contracts()
    with tempfile.TemporaryDirectory() as temp:
        check_boundary(temp)
        path = Path(temp) / "topology.rs"
        command = ["verus", "--num-threads", "1", path]
        path.write_text(source)
        execute([*command, "--compile", "-o", Path(temp) / "test"], check=True)
        post = "postcondition not satisfied"
        for before, after, diagnostic in [
            ("[t[1], t[2], t[3]]", "[t[2], t[1], t[3]]", post),
            ("[a, c, b]", "[a, b, c]", post),
            (" % 2", " % 1", post),
            ("[3, 4, 2, 1]", "[4, 3, 2, 1]", post),
            ("surface.push(faces[i].1)", "surface.push(faces[i].0)", "invariant not satisfied"),
            ("== face_parity", "!= face_parity", "assertion failed"),
            ("return Err(2)", "return Ok(surface)", post),
            ("i = j;", "i = i;", "decreases not satisfied"),
        ]:
            assert source.count(before) == 1
            path.write_text(source.replace(before, after))
            failure = execute(command, text=True, capture_output=True, check=False)
            if not failure.returncode or diagnostic not in failure.stderr:
                msg = f"Unexpected control for {before}: {failure.stderr}"
                raise RuntimeError(msg)
            sys.stdout.write(f"Verus rejected mutation of {before}\n")


if __name__ == "__main__":
    main()
