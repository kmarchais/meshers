"""Measure a fresh complete call before loading validation dependencies (Linux)."""

import hashlib
import json
import os
import resource
import subprocess
import sys
from pathlib import Path
from time import perf_counter

from pueue_progress import Job

HERE = Path(__file__).parent
REFERENCE = HERE / "2026-12-01/sweep-edges/measurements.json"


def worker(case):
    import meshers
    import numpy as np

    options = dict(method="annular" if case == "tube.step" else "prism", size=0.2, order=2)
    path = HERE / "fixtures" / case
    times = []
    for repeat in range(4):
        start = perf_counter()
        mesh = meshers.generate_cad(path, max_tetrahedra=1_000_000, **options)
        times.append(perf_counter() - start)
        if repeat == 0:
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            returned = [
                line
                for line in Path("/proc/self/status").read_text().splitlines()
                if line.startswith(("VmRSS:", "VmHWM:"))
            ]
            os.environ.pop("SWEEP_TRACE", None)
        if repeat < 3:
            del mesh
    hashes = {
        key: hashlib.sha256(value).hexdigest()
        for key, value in vars(mesh).items()
        if isinstance(value, np.ndarray)
    }
    hashes["periodic_pairs"] = [
        hashlib.sha256(a.tobytes()).hexdigest() for a in mesh.periodic_pairs
    ]
    ref = json.loads(REFERENCE.read_text())["runs"]["base"][case + "/0.2"]
    assert hashes == ref["hashes"]
    cells = len(mesh.tetrahedra)
    geometry = None
    if "SWEEP_COMPACT" in os.environ and "SWEEP_PROFILE_BASE" not in os.environ:
        import gmsh
        from benchmarks.cad.profile_tet10 import _metrics
        from demos.solver.cad_tube_quadratic import quadratic_exterior

        quadratic_exterior(mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        entity = gmsh.model.addDiscreteEntity(3)
        gmsh.model.mesh.addNodes(3, entity, np.arange(1, len(mesh.points) + 1), mesh.points.ravel())
        order = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
        gmsh.model.mesh.addElementsByType(entity, 11, [], (mesh.tetrahedra[:, order] + 1).ravel())
        geometry = _metrics(path.stem)
        gmsh.finalize()
        assert geometry["minimum_det"] > 0 and geometry["relative_volume_error"] < 4e-7
    del mesh
    assert len(meshers.generate_cad(path, max_tetrahedra=cells, **options).tetrahedra) == cells
    try:
        meshers.generate_cad(path, max_tetrahedra=cells - 1, **options)
    except Exception as exc:
        assert "budget" in str(exc) or "max_tetrahedra" in str(exc)
        error = str(exc)
    else:
        raise AssertionError("under-budget mesh accepted")
    print(
        json.dumps(
            dict(
                times=times,
                peak_kib=peak,
                returned=returned,
                geometry=geometry,
                hashes=hashes,
                cells=cells,
                rejection=error,
            )
        )
    )


def main():
    if len(sys.argv) == 3:
        worker(sys.argv[2])
        return
    cases = ["notch.step", "tube.step", "plate.step"]
    trace = "SWEEP_TIMING_ONLY" not in os.environ
    results = {}
    with Job(parts=cases) as job:
        for index, case in enumerate(cases):
            variants = ["base", "compact", "stencil", "combined"]
            if bool(index % 2) == trace:
                variants.reverse()
            with job.part(case) as part:
                for i, variant in enumerate(variants):
                    part.update(i / 4, variant, size_mm=0.2, force=True)
                    env = os.environ.copy()
                    for key in ("SWEEP_TRACE", "SWEEP_PROFILE_BASE", "SWEEP_COMPACT"):
                        env.pop(key, None)
                    if trace:
                        env["SWEEP_TRACE"] = "1"
                    if variant in {"base", "compact"}:
                        env["SWEEP_PROFILE_BASE"] = "1"
                    if variant in {"compact", "combined"}:
                        env["SWEEP_COMPACT"] = "1"
                    proc = subprocess.run(
                        [sys.executable, "-m", "benchmarks.cad.sweep_rss", "--worker", case],
                        capture_output=True,
                        text=True,
                        env=env,
                    )
                    if proc.returncode:
                        raise RuntimeError(proc.stderr)
                    result = json.loads(proc.stdout.strip().splitlines()[-1])
                    if trace:
                        result["trace"] = proc.stderr.split("RSS numpy")[0].splitlines()
                        result["numpy"] = next(
                            s for s in proc.stderr.splitlines() if s.startswith("RSS numpy")
                        )
                    results[case + "/" + variant] = result
                    Path(sys.argv[1]).write_text(json.dumps(results, indent=2) + "\n")
                job.result(case, variants=4)


if __name__ == "__main__":
    main()
