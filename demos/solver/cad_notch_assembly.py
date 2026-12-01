# Copyright (c) 2026 Kevin Marchais
"""Compare certified affine Tet10 integration on matched curved notch meshes."""

import argparse
import cProfile
import hashlib
import json
import multiprocessing
import pstats
from itertools import product
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import meshers
import numpy as np

import cad_notch_curved as notch
from pueue_progress import Job

tet = notch.tet


def worker(case, route, mode):
    stats = {}
    original = tet._stiffness

    def assemble(xyz, cells, **kwargs):
        start = perf_counter()
        if mode == "verify":
            profile = cProfile.Profile()
            baseline, audit = profile.runcall(original, xyz, cells, **kwargs)
            times = pstats.Stats(profile).stats
            stats["profile_self_seconds"] = {
                f"{Path(file).name}@{line} {name}": item[2]
                for (file, line, name), item in sorted(times.items(), key=lambda p: -p[1][2])[:10]
            }
        matrix, quality = original(xyz, cells, mixed=mode != "baseline", **kwargs)
        stats["stiffness_seconds"] = perf_counter() - start
        stats["mesh_sha256"] = hashlib.sha256(xyz.tobytes() + cells.tobytes()).hexdigest()
        if mode == "verify":
            stats["affine_cells"] = int(tet._affine_cells(xyz[cells]).sum())
            delta = matrix - baseline
            rel = np.linalg.norm(delta.data) / np.linalg.norm(baseline.data)
            stats["relative_stiffness_difference"] = float(rel)
            assert rel < 1e-12 and audit == quality
        return matrix, quality

    if case == "tube.step":
        mesh = meshers.generate_cad(notch.FIXTURES / case, method="annular", order=2, size=2)
        with patch.object(tet, "_stiffness", assemble):
            row = tet.solve_tube(mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
        row["status"] = "accepted" if row["accepted"] else "missed_target"
    else:
        row = notch.worker(case, route, 0.025 if route == "prism" else None, None, assemble)
    return dict(**row, **stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    cases = [*product(("notch.step", "notch.iges"), ("prism", "gmsh")), ("tube.step", "annular")]
    jobs = [(case, route, mode, r) for r in range(4) for case, route in cases
            for mode in (("verify",) if r == 0 else
                         ("baseline", "mixed") if r % 2 else ("mixed", "baseline"))]
    config = notch.configuration()
    config["gmsh_options"]["Mesh.SecondOrderLinear"] = 0
    result = dict(configuration=config, runs=[])
    with Job(parts=list(map(str, jobs))) as job:
        for case, route, mode, repeat in jobs:
            label = str((case, route, mode, repeat))
            with job.part(label) as part:
                part.update(0, "Assemble and solve", repeat=repeat, force=True)
                start = perf_counter()
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row = pool.apply_async(worker, (case, route, mode)).get(180)
                except Exception as exc:
                    row = dict(status="failed", reason=repr(exc))
                row.update(case=case, route=route, mode=mode, repeat=repeat,
                           worker_wall_seconds=perf_counter() - start)
                result["runs"].append(row)
                output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
                job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
