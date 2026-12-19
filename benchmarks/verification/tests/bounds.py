# Copyright (c) 2026 Kevin Marchais

"""Generate and check binary64 and binary32 rounding certificates."""

import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from support import execute

# Exact dyadic upper endpoints for max(abs(input)) after rescaling.
SPHERE_BOUNDS = (("0.625", 17), ("0.75", 16), ("0.875", 15))


def det(a, b, c):
    return (
        "("
        + "+".join(f"{a}{i}*({b}{j}*{c}{k}-{b}{k}*{c}{j})" for i, j, k in ("xyz", "yzx", "zxy"))
        + ")"
    )


def lift(a):
    return "(" + "+".join(f"{a}{i}*{a}{i}" for i in "xyz") + ")"


def script(lo, hi, *, weak=False):
    # CUDA compilation for the study disables FMA contraction. The inputs
    # are translated grid coordinates. The upper bound need not be tight.
    terms = [lift(a) + "*" + det(*[v for v in "abcd" if v != a]) for a in "abcd"]
    sphere = "{}-{}+{}-{}".format(*terms)
    orient = det("a", "b", "c")
    inputs = [f"{v}{i} in [-{hi},{hi}]" for v in "abcd" for i in "xyz"]
    constraints = " /\\ ".join([f"s in [{lo},{hi}]", *inputs])
    insphere_eps = "1e-30" if weak else "1e-12"
    return f"""@rnd = float<ieee_64,ne>;
orient = {orient};
o rnd= {orient};
sphere = {sphere};
v rnd= {sphere};
olimit rnd= rnd(1e-11)*s*s*s;
vlimit rnd= rnd({insphere_eps})*s*s*s*s*s;
{{ {constraints} ->
    |o-orient| - olimit <= 0 /\\ |v-sphere| - vlimit <= 0 }}
"""


def mixed(hi="1", exponent=14, *, weak=False):
    # The power-of-two scale is exact. Include every input conversion.
    variables = [f"{v}{i}" for v in "abcd" for i in "xyz"]
    conversions = "\n".join(f"f{x} = rnd({x});" for x in variables)
    constraints = " /\\ ".join(f"{x} in [-{hi},{hi}]" for x in variables)
    limit = "1b-50" if weak else f"1b-{exponent}"

    def sphere(prefix):
        names = [prefix + v for v in "abcd"]
        terms = [lift(a) + "*" + det(*[v for v in names if v != a]) for a in names]
        return "{}-{}+{}-{}".format(*terms)

    return f"""@rnd = float<ieee_32,ne>;
{conversions}
orient = {det("a", "b", "c")};
o rnd= {det("fa", "fb", "fc")};
sphere = {sphere("")};
v rnd= {sphere("f")};
{{ {constraints} -> |o-orient| <= 1b-18 /\\ |v-sphere| <= {limit} }}
"""


def run(text):
    return execute(
        ["gappa", "-Eno-auto-dichotomy", "-Bcoq"],
        input=text,
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )


def certify(stem, case):
    stem.with_suffix(".g").write_text(case)
    result = run(case)
    if result.returncode or result.stderr:
        msg = f"{stem}: {result.stderr}"
        raise RuntimeError(msg)
    proof = stem.with_suffix(".v")
    if "Lemma l1 : s1 -> False." not in result.stdout or any(
        word in result.stdout for word in ("Admitted.", "Axiom ", "Hypothesis ")
    ):
        msg = "Missing or incomplete certificate"
        raise RuntimeError(msg)
    proof.write_text(result.stdout)
    execute(["coqc", proof], check=True, timeout=180)


def check(directory, workers=1, progress=None):
    directory.mkdir(exist_ok=True)
    for name in ("Corner", "Midpoint", "Row"):
        source = Path(__file__).parent / "tet10" / f"{name}.g"
        certify(directory / f"Tet{name}", source.read_text())
    certify(directory / "Mixed", mixed())
    for hi, exponent in SPHERE_BOUNDS:
        certify(directory / f"Sphere_{exponent}", mixed(hi, exponent))
    failure = run(mixed(weak=True))
    if not failure.returncode or "BND(|v - sphere|)" not in failure.stderr:
        msg = f"Unexpected FP32 control: {failure.stderr}"
        raise AssertionError(msg)
    sys.stdout.write("Coq checked the Tet10 and FP32 bounds.\n")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        # Three adjoining subintervals cover [2^e, 2^(e+1)].
        jobs = [
            pool.submit(
                certify,
                directory / f"Grid_{exponent}_{left}",
                script(f"{left}b{exponent - 2}", f"{right}b{exponent - 2}"),
            )
            for exponent in range(53)
            for left, right in ((4, 5), (5, 6), (6, 8))
        ]
        for done, future in enumerate(as_completed(jobs), start=1):
            future.result()
            if progress:
                progress.update(done / len(jobs), f"{done} of {len(jobs)} certificates")
    bad = script("1", "2", weak=True)
    failure = run(bad)
    if not failure.returncode or "BND(|v - sphere| - vlimit)" not in failure.stderr:
        msg = f"Unexpected negative control: {failure.stderr}"
        raise AssertionError(msg)
    sys.stdout.write(
        f"Gappa and Coq passed {len(jobs)} intervals for both filters. Weak bound unproved.\n",
    )
