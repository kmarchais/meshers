"""Replay the nearest-sector sleeve experiment with the frozen pressure solvers."""

from functools import partial
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

import meshers
import numpy as np
from pueue_progress import Job

from demos.solver import cad_tube as tube
from cad_sleeve_phase import prototype
from cad_sleeve_transfer import case
from cad_tube_quadratic import gmsh_quadratic, solve_tube
from test_cad_revolution import _offset_bore, _write
from tools.performance_worker import cell_geometry


def tilted(path, frame, route, audit):
    if route == "gmsh":
        xyz, cells, faces, tags = gmsh_quadratic(path, 0.75)
    else:
        generate = {
            "native": meshers.generate_cad,
            "full-radial": partial(prototype, radial_control=True, audit=audit),
            "full": partial(prototype, audit=audit),
            "sector": partial(prototype, reindex=True, audit=audit),
        }[route]
        mesh = generate(path, method="revolution", size=0.75, order=2)
        xyz, cells, faces, tags = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    volume = cell_geometry(xyz[cells]).sum()
    basis = [v.Coord() for v in (frame.XDirection(), frame.YDirection(), frame.Direction())]
    local = (xyz - frame.Location().Coord()) @ np.array(basis).T
    with patch.multiple(tube, INNER=2.0, OUTER=4.0, HEIGHT=3.0):
        return dict(volume_mm3=volume, **solve_tube(local, cells, faces, tags))


def main():
    corpus = Path("benchmarks/cad/corpus")
    rows = []
    pitch = math.tau / 34
    angles = (1.21e-9, 0.717, -2.5 * pitch - 1e-7, -2.5 * pitch, -2.5 * pitch + 1e-7, math.pi)
    with TemporaryDirectory() as folder, Job(parts=["routes"]) as job, job.part("routes") as part:
        cases = [(None, r) for r in ("native", "sector", "gmsh-sewn")]
        cases += [(a, r) for a in angles for r in ("native", "full", "sector", "gmsh")]
        cases.append((0.717, "full-radial"))
        for i, (angle, route) in enumerate(cases):
            part.update(i / len(cases), f"{route} pressure solve", case=i + 1, force=True)
            start = perf_counter()
            audit = {}
            try:
                if angle is None:
                    path = corpus / "oblique-transfer.iges"
                    generate = (
                        partial(prototype, reindex=True, audit=audit)
                        if route == "sector"
                        else meshers.generate_cad
                    )
                    with patch.object(meshers, "generate_cad", generate):
                        row = case(
                            path,
                            "gmsh-sewn" if route == "gmsh-sewn" else "revolution",
                            1.125 if route == "gmsh-sewn" else 0.9375,
                            None,
                        )
                else:
                    path = Path(folder) / "tube.step"
                    shape, frames = _offset_bore(0, angle)
                    _write(shape, path)
                    row = tilted(path, frames[0], route, audit)
            except (ValueError, RuntimeError) as exc:
                row = {"failure": str(exc)}
            elapsed = perf_counter() - start
            if route == "sector" and ("cells" in row or "tetrahedra" in row):
                count = row.get("tetrahedra", row.get("cells"))
                for budget in (count, count - 1):
                    try:
                        result = prototype(
                            path,
                            method="revolution",
                            reindex=True,
                            order=2,
                            size=0.9375 if angle is None else 0.75,
                            max_tetrahedra=budget,
                        )
                        outcome = len(result.tetrahedra)
                    except (ValueError, RuntimeError) as exc:
                        outcome = str(exc)
                    audit.setdefault("budget_outcomes", {})[budget] = outcome
            if angle is None and "compliance" in row:
                ref = json.loads((corpus / "2026-12-01-sleeve-transfer.json").read_text())[
                    "reference"
                ]
                target, allowance = ref["compliance"][-1], ref["allowance"]
                error = (abs(row["compliance"] - target) + allowance) / (target - allowance)
                row.update(relative_error=error, accepted=error <= 0.01 and row["residual"] <= 1e-8)
                row["status"] = "accepted" if row["accepted"] else "failed"
            rows.append(dict(angle=angle, route=route, audit=audit, elapsed_s=elapsed, **row))
            (corpus / "2026-12-01-sleeve-sector.json").write_text(json.dumps(rows, indent=2) + "\n")
        part.update(1, "Finished pressure solves", cases=len(rows), force=True)


if __name__ == "__main__":
    main()
