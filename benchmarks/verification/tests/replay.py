# Copyright (c) 2026 Kevin Marchais

"""Replay scalar predicate source on the host against arbitrary precision integers."""

import ctypes
import os
import random
import sys
import tempfile
from hashlib import sha256
from itertools import permutations
from pathlib import Path

from bounds import SPHERE_BOUNDS
from support import HERE, ROOT, execute


def determinant(rows):
    # Leibniz expansion, independent of the factored CUDA formula.
    value = 0
    for perm in permutations(range(len(rows))):
        term = 1
        for i, col in enumerate(perm):
            term *= rows[i][col]
            for j in range(i):
                if perm[j] > col:
                    term = -term
        value += term
    return value


def inputs():
    rng = random.Random(3179)  # ruff: ignore[suspicious-non-cryptographic-random-usage] - reproducible geometry fixtures
    for k in range(54):
        scale = 1 << k
        zero = (0, 0, 0)
        axes = [(scale, 0, 0), (0, scale, 0), (0, 0, scale)]
        # Sphere through the origin and axis points. Probe a different corner.
        for dx in [-1, 0, 1]:
            if 0 <= scale + dx <= 2**53:
                yield [zero, *axes], (scale + dx, scale, scale)
        for _ in range(16):
            a, b, c, d, x = [tuple(rng.randrange(scale + 1) for _ in range(3)) for _ in range(5)]
            yield [a, b, c, d], x
            # On the plane through the origin, a, b, or a single grid unit off.
            # Halve first so that a+b stays representable.
            a, b = [tuple(v // 2 for v in p) for p in (a, b)]
            for delta in [0, 1]:
                c = tuple(a[i] + b[i] + (delta if i == 2 else 0) for i in range(3))
                if max(c) <= 2**53:
                    yield [a, b, c, d], zero


def predicates():
    resident = ROOT / "benchmarks/schwarz-delaunay/resident"
    grid = "(x * 2f64.powi(40)).round()"
    if grid not in (resident / "src/main.rs").read_text():
        msg = "Review the resident coordinate conditioning."
        raise RuntimeError(msg)
    build = next(
        line
        for line in (resident / "README.md").read_text().splitlines()
        if "nvcc" in line and "cavities.cu" in line
    )
    if "--fmad=false" not in build.split() or any(
        flag in build for flag in ("fast_math", "ftz=true", "fmad=true")
    ):
        msg = "Review the resident CUDA rounding mode."
        raise RuntimeError(msg)
    source = (resident / "cavities.cu").read_text()
    helpers = source[source.index("__device__ double3 sub") : source.index("__global__ void apply")]
    orientation = source[
        source.index("__device__ int orient_filtered") : source.index(
            "__device__ bool noncollinear",
        )
    ]
    if (
        sha256((helpers + orientation).encode()).hexdigest()
        != "a067910333ac7a8718dd2f41204f4fd5a4863e38898e57ee94d54d58a1639fe6"
    ):
        msg = "The predicate source changed. Review the arithmetic model first."
        raise RuntimeError(msg)
    mixed = (resident / "orientation.cuh").read_text() + (HERE / "mixed.h").read_text()
    if sha256(mixed.encode()).hexdigest() != (
        "372b9f30c4b789373873caaec6bc319fea32c7d1a4012793441896f41002c6b9"
    ):
        msg = "Review the binary32 model after changing the mixed filter."
        raise RuntimeError(msg)
    thresholds = " ".join(f"u <= {hi} ? 0x1p-{exponent}f :" for hi, exponent in SPHERE_BOUNDS)
    # Compile both configurations of the actual resident decision, including
    # the coplanar branch and the retry sentinel on the FP64 fallback.
    candidate = (
        "\n#define MESHERS_FP32_ORIENTATION\n"
        + orientation.replace("int orient_filtered(", "int orient_mixed(")
        + "\n#undef MESHERS_FP32_ORIENTATION\n"
    )
    return helpers + mixed.replace("/* BOUNDS */", thresholds) + orientation + candidate


def main():
    cpp = (
        """
#include <math.h>
#define __device__
struct double3 { double x, y, z; };
"""
        + predicates()
        + """
extern "C" int check(const double3 *p, int mode) {
    double3 a=sub(p[0],p[4]), b=sub(p[1],p[4]), c=sub(p[2],p[4]);
    if (mode == 0) return orient_filtered(p[0], p[1], p[2], p[4]);
    if (mode == 1) return inside(a,b,c,sub(p[3],p[4]));
    if (mode == 3) return fast_orient(a,b,c);
    if (mode == 4) return fast_sphere(a,b,c,sub(p[3],p[4]));
    if (mode == 5) return orient_mixed(p[0], p[1], p[2], p[4]);
    double v = det(a,b,c);
    return (v > 0) - (v < 0);
}
"""
    )
    with tempfile.TemporaryDirectory(dir=".") as scratch:
        lib = Path(scratch) / "host.so"
        execute(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O2",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                "-x",
                "c++",
                "-",
                "-o",
                lib,
            ],
            input=cpp,
            text=True,
            check=True,
        )
        check = ctypes.CDLL(str(lib.resolve())).check
        check.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.c_int]
        accepted = [0, 0]
        fast = [0, 0]
        uncertain = [0, 0]
        noisy = 0
        for points, x in inputs():
            xyz = (ctypes.c_double * 15)(*(v for p in [*points, x] for v in p))
            shifted = [tuple(v - t for v, t in zip(p, x, strict=True)) for p in points]
            lifted = [(sum(v * v for v in p), *p) for p in shifted]
            for mode, matrix in enumerate([shifted[:3], lifted]):
                exact = determinant(matrix)
                sign = (exact > 0) - (exact < 0)
                value = check(xyz, mode)
                if mode == 0:
                    assert check(xyz, 5) == value, (points, x, value)
                first = check(xyz, mode + 3)
                if first:
                    assert first == sign
                    fast[mode] += 1
                if mode == 0 and check(xyz, 2) != sign:
                    if not noisy:
                        sys.stdout.write(
                            f"First raw orientation sign mismatch {points[:3]} {x} "
                            f"det {exact}, raw sign {check(xyz, 2)}, filter {value}\n",
                        )
                    noisy += 1
                if value == (2 if mode == 0 else 0):
                    uncertain[mode] += 1
                elif value != sign:
                    raise AssertionError((points, x, mode, exact, value))
                else:
                    accepted[mode] += 1
        if not noisy or not all(accepted) or not all(uncertain) or not all(fast):
            msg = "Missing coverage"
            raise AssertionError(msg)
        sys.stdout.write(
            f"Orientation / in-sphere accepted {accepted}, deferred {uncertain}, "
            f"FP32 accepted {fast}, raw sign mismatches {noisy}\n",
        )


if __name__ == "__main__":
    main()
