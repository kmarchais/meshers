# ruff: ignore[implicit-namespace-package]
"""Measure generation high-water RSS before validating each mesh in an isolated process."""

import argparse
import hashlib
import json
import resource
import subprocess
import sys
from pathlib import Path
from time import perf_counter

from pueue_progress import Job

CASES = ["notch.step", "notch.iges", "tube.step", "tube.iges", "plate.step"]
SIZES = [0.4, 0.25, 0.2]
BUDGET = 1_000_000


def measure(case, size):
    import gmsh
    import meshers
    import numpy as np

    from benchmarks.cad.profile_tet10 import FIXTURES, _metrics
    from demos.solver.cad_tube_quadratic import quadratic_exterior

    path = FIXTURES / case
    method = "annular" if path.stem == "tube" else "prism"
    times = []
    for repeat in range(4):
        start = perf_counter()
        mesh = meshers.generate_cad(path, method=method, size=size, order=2, max_tetrahedra=BUDGET)
        times.append([perf_counter() - start, mesh.diagnostics["native_mesh_seconds"]])
        if repeat == 0:
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if repeat < 3:
            del mesh
    arrays = {}
    for key, value in vars(mesh).items():
        if isinstance(value, np.ndarray):
            arrays[key] = hashlib.sha256(value.tobytes()).hexdigest()
    arrays["periodic_pairs"] = [
        hashlib.sha256(a.tobytes()).hexdigest() for a in mesh.periodic_pairs
    ]
    quadratic_exterior(mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    entity = gmsh.model.addDiscreteEntity(3)
    gmsh.model.mesh.addNodes(3, entity, np.arange(1, len(mesh.points) + 1), mesh.points.ravel())
    order = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
    gmsh.model.mesh.addElementsByType(entity, 11, [], (mesh.tetrahedra[:, order] + 1).ravel())
    result = _metrics(path.stem)
    gmsh.finalize()
    return dict(times_complete_native_s=times, peak_kib=rss, hashes=arrays, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case")
    parser.add_argument("--size", type=float)
    args = parser.parse_args()
    if args.case:
        print(json.dumps(measure(args.case, args.size)))
        return
    rows = {}
    with Job(parts=CASES) as job:
        for case in CASES:
            with job.part(case) as part:
                for i, size in enumerate(SIZES):
                    part.update(
                        i / len(SIZES), "Generate and validate Tet10", size_mm=size, force=True
                    )
                    cmd = [
                        sys.executable,
                        "-m",
                        "benchmarks.cad.sweep_edge_profile",
                        str(args.output),
                        "--case",
                        case,
                        "--size",
                        str(size),
                    ]
                    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
                    rows[f"{case}/{size}"] = (
                        json.loads(proc.stdout.strip().splitlines()[-1])
                        if not proc.returncode
                        else {"error": proc.stderr[-1500:]}
                    )
                    args.output.write_text(json.dumps(rows, indent=2) + "\n")
                job.result(case, sizes=len(SIZES))


if __name__ == "__main__":
    main()
