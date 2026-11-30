"""Measure radial subdivision of two hash-pinned visibility-kernel fan meshes."""

import argparse
import json
import multiprocessing
import subprocess
import time
from pathlib import Path

import numpy as np
from cad_t20 import CASE, ROOT, solve_energy
from pueue_progress import Job

from tools.cad_benchmark import FIXTURES, _configuration, _digest
from tools.cad_partition import RELATIVE_DISTANCE_LIMIT, _check_geometry, _inspect, _wheel_files

KEYS = ("points", "tetrahedra", "surface", "boundary_tags")
RADII = (0.32, 0.60, 0.82)


def evaluate(case, archive_dir, binary, level, radii):
    replay = json.loads((ROOT / "benchmarks/cad/partition/2026-12-01-replay.json").read_text())
    divisions = 3 if case == CASE else 4
    old = next(r for r in replay["runs"] if r["case"] == case and r["divisions"] == divisions)
    archive = archive_dir / old["archive"]["name"]
    step = _wheel_files()[0][CASE] if case == CASE else FIXTURES / case
    if _digest(archive) != old["archive"]["sha256"] or _digest(step) != old["sha256"]:
        raise ValueError("Archived fan or STEP digest mismatch")
    with np.load(archive) as mesh:
        arrays = tuple(mesh[k] for k in KEYS)
    start = time.perf_counter()
    if radii or level:
        request = {k: a.tolist() for k, a in zip(KEYS, arrays, strict=True)}
        proc = subprocess.run(
            [binary, str(level), *map(str, radii)],
            input=json.dumps(request),
            text=True,
            capture_output=True,
            check=True,
            timeout=120,
        )
        response = json.loads(proc.stdout)
        arrays = tuple(np.asarray(response[k]) for k in KEYS)
    elapsed = time.perf_counter() - start
    cad = _inspect(step)
    audit = dict(case=case, boundary_limit_mm=cad["max_extent_mm"] * RELATIVE_DISTANCE_LIMIT)
    _check_geometry(step, cad, arrays, audit)
    generation = old["inspection_and_generation_seconds"]
    if case == CASE:
        result = solve_energy(step, arrays, audit, generation, elapsed)
    else:
        pressure = audit.get("tube_pressure", {})
        result = dict(
            geometry=audit,
            generation_seconds=generation,
            refinement_seconds=elapsed,
            status="accepted" if pressure.get("accepted") else "missed_target",
        )
        if audit["status"] != "ok":
            result["status"] = "geometry_failed"
        if "assembly_seconds" in pressure:
            result["generation_through_solve_seconds"] = (
                generation + elapsed + pressure["assembly_seconds"] + pressure["solve_seconds"]
            )
    return dict(result, archive_sha256=_digest(archive), step_sha256=_digest(step))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_dir", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    settings = [
        (case, level, radii)
        for case in (CASE, "tube.step")
        for level, radii in ((0, ()), (0, RADII), (1, (0.5,)), (1, RADII))
    ]
    labels = [f"{case} skin {level} inner shells {len(radii)}" for case, level, radii in settings]
    result = dict(configuration=_configuration(), binary_sha256=_digest(args.binary), runs=[])
    for source in (
        "demos/solver/cad_radial.py",
        "crates/meshers-core/examples/cad_radial_fan.rs",
        "demos/solver/cad_t20.py",
        "tools/cad_partition.py",
        "tools/cad_corpus.py",
    ):
        result["configuration"]["script_sha256"][source] = _digest(ROOT / source)
    with Job(parts=labels) as job:
        for (case, level, radii), label in zip(settings, labels, strict=True):
            with job.part(label) as part:
                part.update(
                    0, "Audit geometry and solve elasticity", inner_shells=len(radii), force=True
                )
                with multiprocessing.get_context("spawn").Pool(1) as pool:
                    try:
                        row = pool.apply_async(
                            evaluate, (case, args.archive_dir, args.binary, level, radii)
                        ).get(180)
                    except Exception as exc:
                        row = dict(status="failed", reason=str(exc))
                result["runs"].append(dict(case=case, shell_level=level, radii=radii, **row))
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
