# Copyright (c) 2026 Kevin Marchais

"""Replay the Meshers Tet10 bound on physical and exactly normalized coordinates."""

import math
import struct
import sys
import tempfile
from fractions import Fraction
from hashlib import sha256
from itertools import product, starmap
from pathlib import Path

from replay import determinant
from support import CORE, HERE, example, execute, function, workspace

EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
VERTICES = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
NODES = VERTICES + [
    tuple((VERTICES[i][k] + VERTICES[j][k]) / 2 for k in range(3)) for i, j in EDGES
]


def normalized(points):
    """Return normalized coordinates rounded once, or None for a flat axis or nonfinite input."""
    if not all(math.isfinite(x) for p in points for x in p):
        return None
    axes = []
    for axis in zip(*points, strict=True):
        delta = [Fraction(x) - Fraction(axis[0]) for x in axis]
        scale = max(map(abs, delta))
        if not scale:
            return None
        axes.append([float(d / scale) for d in delta])
    return list(zip(*axes, strict=True))


def rust_source():
    quadratic = (CORE / "quadratic.rs").read_text()
    lib = (CORE / "lib.rs").read_text()
    positivity = (CORE / "quadratic/positivity.rs").read_text().split("#[cfg(test)]")[0]
    local = (CORE / "quadratic/local.rs").read_text()
    edges = next(line for line in quadratic.splitlines() if line.startswith("pub const EDGES:"))
    shared = "\n".join([
        "type Point = [f64; 3];",
        edges,
        function(lib, "sub"),
        function(lib, "dot"),
        function(lib, "cross"),
        function(quadratic, "samples"),
        function(quadratic, "jacobian_matrix"),
        function(quadratic, "jacobian"),
        function(quadratic, "signed_volume"),
    ])
    digest = sha256((shared + local + positivity).encode()).hexdigest()
    if digest != "f29479221e1d613dcc1503da01cebe05517e72a3b89906d6bb89d2b4e8ec85ab":
        msg = f"Review Tet10 arithmetic and depth limit, digest {digest}"
        raise RuntimeError(msg)
    # The reference call bypasses the production normalization only.
    return "\n".join([
        shared,
        "mod local {",
        local,
        "pub(super) fn reference(nodes: [Point; 10]) -> bool {",
        "Local { nodes, volume_exponent: 0 }.positive() }",
        "}",
        "use local::Local;",
        "mod positivity {",
        positivity,
        "}",
        (HERE / "tet10/driver.rs").read_text(),
    ])


def cases():
    identity = NODES
    folded = [(r, (r - 0.38) * s, (r - 0.42) * t) for r, s, t in NODES]
    twist = [(r, (r - 0.4) * s - 0.025 * t, (r - 0.4) * t + 0.025 * s) for r, s, t in NODES]
    inverted = [(s, r, t) for r, s, t in NODES]
    for name, nodes, expected in [
        ("affine", identity, True),
        ("twist", twist, True),
        ("fold", folded, False),
        ("reversed", inverted, False),
    ]:
        for powers in [(e, e, e) for e in (-1000, -400, -1, 0, 400, 1000)] + [
            (-770, 122, 865),
            (600, -538, -538),
            (900, -600, -600),
        ]:
            points = [tuple(starmap(math.ldexp, zip(p, powers, strict=True))) for p in nodes]
            yield f"{name}{powers}", points, expected

    # An affine inverted map. The two small components of the cross product
    # round to zero before the large first row can multiply them.
    matrix = [[1, -8, 0], [0, 2, 1], [1, 0, 2]]
    assert determinant(matrix) == -4
    witness = [
        tuple(
            math.ldexp(sum(row[k] * p[k] for k in range(3)), e)
            for row, e in zip(matrix, (600, -538, -538), strict=True)
        )
        for p in NODES
    ]
    yield "inverted-underflow", witness, False
    # The four vertices now form a positive linear tet. The quadratic map
    # has determinant (16*r - 4) * 2^-476, negative on r < 1/4.
    yield (
        "fold-underflow",
        [
            (
                math.ldexp(r - 8 * s, 600),
                math.ldexp(2 * s + t, -538),
                math.ldexp(2 * t + r * (1 - r), -538),
            )
            for r, s, t in NODES
        ],
        False,
    )
    yield "subnormal", [tuple(math.ldexp(x, -1073) for x in p) for p in identity], True
    yield "translated", [tuple(1e12 + x for x in p) for p in identity], True
    yield (
        "difference-overflow",
        [((2 * r - 1) * sys.float_info.max, s, t) for r, s, t in identity],
        True,
    )
    yield "flat", [(r, s, 0) for r, s, _ in identity], False
    yield "collapsed-offset", [tuple(1e20 + x for x in p) for p in identity], False
    yield "nonfinite", [(math.inf, 0, 0), *identity[1:]], False


def gyroid(temp):
    workspace(Path(temp))
    driver = example(Path(temp), HERE / "tet10/gyroid.rs")
    data = execute([driver], check=True, stdout=-1).stdout
    assert data
    for i, values in enumerate(struct.iter_unpack("<30d", data)):
        yield f"gyroid-{i}", [values[k : k + 3] for k in range(0, 30, 3)], True


def exact_volume(axes):
    """Integrate via quadratic Bernstein control points, without quadrature.

    Returns:
        The exact rational integral of the cubic Jacobian.
    """
    rows = []
    denom = math.factorial(6)
    for axis in axes:
        # Dyadic input. Work in integers until the final division.
        scale = max(x.denominator for x in axis)
        denom *= scale
        x = [v.numerator * (scale // v.denominator) for v in axis]
        # Twice the symmetric control net. The derivative along reference
        # direction j is the difference of columns j and 0, affine in L.
        net = [[0] * 4 for _ in range(4)]
        for i in range(4):
            net[i][i] = 2 * x[i]
        for m, (i, j) in enumerate(EDGES, start=4):
            net[i][j] = net[j][i] = 4 * x[m] - x[i] - x[j]
        rows.append([(b - a, c - a, d - a) for a, b, c, d in net])
    total = 0
    for i, j, k in product(range(4), repeat=3):
        # Integral of L_i L_j L_k is the product of multiplicity factorials / 6!.
        weight = {1: 6, 2: 2, 3: 1}[len({i, j, k})]
        total += weight * determinant([rows[0][i], rows[1][j], rows[2][k]])
    return Fraction(total, denom)


def check_coordinates(points, values):
    # Check the numerical premise of Corner.g independently of the shape
    # functions. Infer the binary exponent from the rounded maximum.
    if not all(math.isfinite(x) for p in points for x in p):
        assert not values
        return
    local_volume, physical_volume, *values = values
    assert len(values) == 30
    axes = []
    factor = Fraction(1)
    for k, axis in enumerate(zip(*points, strict=True)):
        delta = [Fraction(x) - Fraction(axis[0]) for x in axis]
        size = max(map(abs, delta))
        # Reduce the magnitude before rounding, so even differences above
        # binary64's range can be checked. Rounding can cross a binade.
        exponent = size.numerator.bit_length() - size.denominator.bit_length()
        exponent += math.frexp(float(size / (Fraction(2) ** exponent)))[1]
        scale = Fraction(2) ** exponent
        axes.append([x / scale for x in delta])
        factor *= scale
        for exact, actual in zip(delta, values[k::3], strict=True):
            assert abs(exact) <= scale
            assert abs(Fraction(actual) - exact / scale) <= Fraction(1, 2**53)
    exact = exact_volume(axes)
    assert abs(Fraction(local_volume) - exact) <= Fraction(1, 2**33)
    # Check restoration independently. Allow a subnormal rounding in each
    # direction when two successive power-of-two steps underflow.
    restored = Fraction(local_volume) * factor
    if math.isinf(physical_volume):
        assert abs(restored) > sys.float_info.max
        assert (physical_volume > 0) == (restored > 0)
    else:
        assert abs(Fraction(physical_volume) - restored) <= Fraction(1, 2**1074)


def compare(binary, dataset):
    records = []
    for _, points, _ in dataset:
        coords = normalized(points)
        records.extend([points, coords or [(0, 0, 0)] * 10])
    data = "\n".join(" ".join(str(x) for p in nodes for x in p) for nodes in records)
    result = execute([binary], input=data, text=True, capture_output=True, check=True)
    for line, (name, points, expected) in zip(result.stdout.splitlines(), dataset, strict=True):
        production, reference, *coordinates = line.split()
        check_coordinates(points, list(map(float, coordinates)))
        assert reference == str(expected).lower(), (name, expected, reference)
        assert production == reference, (name, production, reference)
    sys.stdout.write(f"Tet10 {len(dataset)} cases passed decision and signed-volume checks\n")


def main():
    # Independent reference check for a cubic Jacobian. The map is
    # (r + r²/2, s + s²/2, t + t²/2), so det J = (1+r)(1+s)(1+t).
    axes = [[Fraction(x + x * x / 2) for x in axis] for axis in zip(*NODES, strict=True)]
    # 1/6 + 3/24 + 3/120 + 1/720
    assert exact_volume(axes) == Fraction(229, 720)
    with tempfile.TemporaryDirectory() as temp:
        binary = str(Path(temp) / "tet10")
        execute(
            ["rustc", "--edition=2024", "-O", "-", "-o", binary],
            input=rust_source(),
            text=True,
            check=True,
        )
        compare(binary, list(cases()))
        compare(binary, list(gyroid(temp)))


if __name__ == "__main__":
    main()
