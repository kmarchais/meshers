# Copyright (c) 2026 Kevin Marchais

"""Compare a Rattle face checker with exact Tet4 geometry on trusted fixtures."""

import math
import shutil
import struct
import subprocess  # ruff: ignore[suspicious-subprocess-import] - run the local experimental checker
import sys
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path

import meshers

RECORD = struct.Struct("<IIIB")


def cyclic(f):
    return min(f, f[1:] + f[:1], f[2:] + f[:2])


def stream(tets, surface):
    # Orient by alternating the sign of the deleted vertex. Leave sorting
    # within each triangle, winding and run lengths to the Rattle program.
    rows = [(f, 1) for f in surface]
    for tet in tets:
        for i in range(4):
            face = tet[:i] + tet[i + 1 :]
            rows.append((face[::-1] if i % 2 else face, 0))
    rows.sort(key=lambda row: sorted(row[0]))
    return b"".join(RECORD.pack(*f, flag) for f, flag in rows)


def det(a, b, c):
    return sum(a[i] * (b[j] * c[k] - b[k] * c[j]) for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)])


def exact_volume(points, tets, surface):
    # All binary64 coordinates are dyadic. Lift them to one integer grid.
    ratios = [[float(v).as_integer_ratio() for v in p] for p in points]
    scale = max(d for p in ratios for _, d in p)
    grid = [[n * (scale // d) for n, d in p] for p in ratios]
    cells = 0
    for tet in tets:
        a, b, c, d = (grid[i] for i in tet)
        v = det(*([x - y for x, y in zip(p, a, strict=True)] for p in (b, c, d)))
        assert v > 0, "nonpositive Tet4"
        cells += v
    skin = sum(det(grid[a], grid[b], grid[c]) for a, b, c in surface)
    assert cells == skin, "surface and cell signed volumes differ"
    return Fraction(cells, 6 * scale**3)


def seam(mesh, axis, pairs):
    mapping = dict(pairs)
    assert len(mapping) == len(set(mapping.values())) == len(pairs) > 0
    for a, b in pairs:
        for k in range(3):
            assert abs(mesh.points[b, k] - mesh.points[a, k] - int(axis == k)) <= 1e-12
    low, high = (mesh.surface[mesh.boundary_tags == 2 * axis + i] for i in (1, 2))
    assert len(low) == len(high) > 0
    for cap, side in [(low, -0.5), (high, 0.5)]:
        expected = mesh.surface[(mesh.points[mesh.surface, axis] == side).all(axis=1)]
        assert cap.tolist() == expected.tolist()
    assert set(low.flat) <= mapping.keys()
    assert sorted(cyclic(tuple(mapping[i] for i in f)) for f in low) == sorted(
        cyclic(tuple(reversed(f))) for f in high
    )


def expect(binary, data, status):
    # Give the experimental ELF only its own image and a pipe of generated data.
    sandbox = shutil.which("bwrap")
    if not sandbox:
        msg = "Install bubblewrap to isolate the reference binary"
        raise FileNotFoundError(msg)
    run = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - absolute path, fixed arguments
        [
            sandbox,
            "--unshare-all",
            "--die-with-parent",
            "--ro-bind",
            binary,
            "/check",
            "--",
            "/check",
        ],
        input=data,
        timeout=10,
        check=False,
    )
    assert run.returncode == status, (status, run.returncode)


def controls(binary):
    # A cyclic rotation preserves winding. Swapping two indices reverses it.
    faces = list(permutations((0, 257, 2**32 - 1)))
    for a, b in product(faces, repeat=2):
        for s, t in product((0, 1), repeat=2):
            valid = (
                (cyclic(a) == cyclic(b))
                if s + t == 1
                else (not s and not t and cyclic(a) != cyclic(b))
            )
            expect(binary, RECORD.pack(*a, s) + RECORD.pack(*b, t), 0 if valid else 5)
    first = RECORD.pack(0, 1, 2, 0)
    second = RECORD.pack(0, 2, 1, 0)
    for data, status in [
        (b"", 2),
        (first, 2),
        (first[:-1], 1),
        (RECORD.pack(0, 1, 2, 2), 1),
        (RECORD.pack(0, 1, 1, 0), 3),
        (first + second + first, 4),
        (first + second + RECORD.pack(1, 2, 3, 0) + RECORD.pack(1, 3, 2, 0) + first, 6),
    ]:
        expect(binary, data, status)
    sys.stdout.write("144 ordered pairs and 7 malformed streams matched\n")


def rejects(check, *args: object):
    try:
        check(*args)
    except AssertionError:
        return
    msg = f"{check.__name__} missed a corruption"
    raise AssertionError(msg)


def audit(binary, name, mesh):
    tets = [tuple(map(int, t)) for t in mesh.tetrahedra]
    skin = [tuple(map(int, f)) for f in mesh.surface]
    assert all(0 <= i < len(mesh.points) for f in tets + skin for i in f)
    volume = exact_volume(mesh.points, tets, skin)
    assert math.isclose(float(volume), mesh.diagnostics["volume"], rel_tol=1e-12)
    expect(binary, stream(tets, skin), 0)
    expect(binary, stream(tets, skin[1:]), 2)
    expect(binary, stream(tets, [skin[0][::-1], *skin[1:]]), 5)
    expect(binary, stream([*tets, tets[0]], skin), 4)
    a, b, c, d = tets[0]
    inverted = [(b, a, c, d), *tets[1:]]
    rejects(exact_volume, mesh.points, inverted, skin)
    expect(binary, stream(inverted, skin), 5)
    if name == "gyroid":
        for axis, pairs in enumerate(mesh.periodic_pairs):
            rows = [tuple(map(int, p)) for p in pairs]
            seam(mesh, axis, rows)
            rejects(seam, mesh, axis, [rows[0], *rows])
            (a, b), (c, d) = rows[:2]
            rejects(seam, mesh, axis, [(a, d), (c, b), *rows[2:]])
    sys.stdout.write(f"{name} {len(tets)} Tet4, {len(skin)} faces, volume {float(volume):.16g}\n")


def main():
    if not __debug__:
        msg = "Run with Python assertions enabled"
        raise RuntimeError(msg)
    binary = Path(sys.argv[1]).resolve(strict=True)
    controls(binary)
    opts = {"bounds": (-0.5, 0.5) * 3, "threads": 1, "order": 1, "geometry_tolerance": 1.0}
    audit(
        binary,
        "sphere",
        meshers.generate(
            lambda x, y, z: x * x + y * y + z * z - 0.16,
            cells=6,
            optimize_passes=0,
            **opts,
        ),
    )
    audit(
        binary,
        "gyroid",
        meshers.generate(
            "gyroid",
            band=(-0.55, 0.55),
            periodic=(True,) * 3,
            cells=9,
            optimize_passes=1,
            **opts,
        ),
    )


if __name__ == "__main__":
    main()
