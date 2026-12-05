# ruff: ignore[implicit-namespace-package] - standalone benchmark assets.
# Copyright (c) 2026 Kevin Marchais
"""Measure one uninstrumented extension in a fresh Linux process."""

import hashlib
import json
import resource
import sys
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np


def check_geometry(geometry: dict[str, float], *, volume_tolerance: float) -> None:
    """Check the minimum Jacobian and the case-specific relative volume tolerance.

    Raises:
        AssertionError: The Jacobian is nonpositive or the volume error exceeds the tolerance.
    """
    if not (geometry["minimum_det"] > 0 and geometry["relative_volume_error"] < volume_tolerance):
        msg = f"Tet10 geometry outside tolerance: {geometry}"
        raise AssertionError(msg)


def check_budget(path: Path, options: dict, cells: int) -> str:
    """Return the rejection message after checking the exact budget and one cell below it.

    Returns:
        The mesher's under-budget rejection message.

    Raises:
        AssertionError: The exact budget changes the count or the smaller budget succeeds.
    """
    if len(meshers.generate_cad(path, **options, max_tetrahedra=cells).tetrahedra) != cells:
        msg = "Exact cell budget changed the mesh size"
        raise AssertionError(msg)
    return budget_rejection(path, options, cells - 1)


def budget_rejection(path: Path, options: dict, limit: int) -> str:
    """Require the mesher to reject the supplied cell limit.

    Returns:
        The budget rejection message.

    Raises:
        AssertionError: Generation succeeds.
        ValueError: The mesher rejects another input option.
        meshers.MeshingError: Generation fails for a reason unrelated to the budget.
    """
    try:
        meshers.generate_cad(path, **options, max_tetrahedra=limit)
    except (ValueError, meshers.MeshingError) as exc:
        if "budget" not in str(exc) and "max_tetrahedra" not in str(exc):
            raise
        return str(exc)
    msg = "under-budget mesh accepted"
    raise AssertionError(msg)


def measure(path: Path) -> dict[str, object]:
    """Return generation times, first-call RSS, mesh digests and geometry measurements."""
    tube = "tube" in path.stem
    options = {"method": "annular" if tube else "prism", "size": 0.25, "order": 2}
    times = []
    repetitions = 4
    for repeat in range(repetitions):
        start = perf_counter()
        mesh = meshers.generate_cad(path, **options)
        times.append(perf_counter() - start)
        if repeat == 0:
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if repeat + 1 < repetitions:
            del mesh

    # Load Gmsh and VTK after capturing the generation high-water mark.
    from benchmarks.cad.profile_tet10 import validate_tet10  # ruff: ignore[import-outside-top-level]

    geometry = validate_tet10(mesh, "tube" if tube else "notch", single_thread=True)
    check_geometry(geometry, volume_tolerance=1e-6)
    check_budget(path, options, len(mesh.tetrahedra))
    hashes = {
        k: hashlib.sha256(v).hexdigest() for k, v in vars(mesh).items() if isinstance(v, np.ndarray)
    }
    hashes["pairs"] = [hashlib.sha256(v).hexdigest() for v in mesh.periodic_pairs]
    return {"times": times, "peak_kib": peak, "hashes": hashes, "geometry": geometry}


if __name__ == "__main__":
    print(json.dumps(measure(Path(sys.argv[1]))))  # ruff: ignore[print] - CLI result.
