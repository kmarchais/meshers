# Copyright (c) 2026 Kevin Marchais
"""Train local sizes on upright STEP and freeze them before the rotated fixtures."""

import json
import multiprocessing
import os
from importlib.metadata import version
import sys
from contextlib import ExitStack
from pathlib import Path
from statistics import median
from unittest.mock import patch

import numpy as np
from meshers import _cad_revolution
from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf
from pueue_progress import Job

import cad_sleeve_quadratic as sleeve
from cad_sleeve_pressure import meridian, solve
from tools.cad_benchmark import _configuration, _digest

CORPUS = Path("benchmarks/cad/corpus")


def distance(zone, r, z):
    if zone == "clamp":
        return abs(z)
    if zone == "bore":
        return abs(r - 2)
    return np.hypot(r - 3.5, z - 2)


def trial(path, route, size, fine, zone, *, band=1.0, pressure=solve):
    oblique = path.name.startswith("oblique")
    inverse = gp_Trsf()
    if oblique:
        inverse.SetRotation(gp_Ax1(gp_Pnt(3, -1, 2), gp_Dir(1, 2, -3)), -0.81)

    def spacing(x, y, z):
        x, y, z = gp_Pnt(x, y, z).Transformed(inverse).Coord()
        d = distance(zone, np.hypot(x, y), z)
        return fine + (size - fine) * min(d / band, 1.0)

    read = _cad_revolution.read_revolution

    def sampled(*args):
        section, torus = read(*args)
        origin, axis, radial, rz, segments, tags, seams = section
        edges, labels = [], []
        for (i, j), tag in zip(segments, tags, strict=True):
            a, b = np.array(rz[i]), np.array(rz[j])
            r, z = (a + b) / 2
            xyz = origin + np.array(axis) * z + np.array(radial) * r
            count = int(np.ceil(np.linalg.norm(b - a) / spacing(*xyz) - 1e-10))
            chain = [i]
            for k in range(1, count):
                chain.append(len(rz))
                rz.append(tuple(a + (b - a) * k / count))
            chain.append(j)
            edges.extend(zip(chain[:-1], chain[1:], strict=True))
            labels.extend([tag] * (len(chain) - 1))
        return (origin, axis, radial, rz, edges, labels, seams), torus

    generate = sleeve.gmsh_quadratic

    def gmsh_local(path, size, prepare=None, **kwargs):
        def configure(g):
            if prepare:
                prepare(g)
            g.option.setNumber("Mesh.MeshSizeMin", fine)
            g.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: spacing(x, y, z))

        return generate(path, size, prepare=configure, **kwargs)

    with ExitStack() as stack:
        if fine:
            stack.enter_context(patch.object(_cad_revolution, "read_revolution", sampled))
            stack.enter_context(patch.object(sleeve, "gmsh_quadratic", gmsh_local))
        return sleeve.evaluate(path, route, size, oblique=oblique, pressure=pressure)


def main():
    out = Path(sys.argv[1])
    baseline = json.loads((CORPUS / "2026-12-01-sleeve-pressure.json").read_text())
    reference = baseline["reference"]
    target, allowance = reference["compliance"][-1], reference["allowance"]
    config = _configuration()
    config["gmsh_options"].update({"Mesh.ElementOrder": 2, "Mesh.Algorithm3D": 1})
    del config["gmsh_sweep"], config["gmsh_algorithm_3d"]
    config["thread_environment"] = {key: os.getenv(key) for key in config["thread_environment"]}
    config["versions"]["scikit-fem"] = version("scikit-fem")
    result = dict(
        configuration=config,
        reference=reference,
        localization={},
        frozen={},
        runs=[],
        inputs={p.name: _digest(p) for p in CORPUS.glob("*stepped-sleeve.*")},
    )
    runs = result["runs"]

    def measure(path, route, size, fine):
        try:
            with multiprocessing.get_context("spawn").Pool(1) as pool:
                row = pool.apply_async(trial, (path, route, size, fine, zone)).get(240)
            if "compliance" in row:
                error = (abs(row["compliance"] - target) + allowance) / (target - allowance)
                row["relative_error_with_allowance"] = error
                row["total_s"] = sum(row[k] for k in ("generation_s", "assembly_s", "solve_s"))
                if error > 0.01 or row["residual"] > 1e-8:
                    row["status"] = "missed_target"
        except Exception as exc:
            row = dict(status="failed", reason=str(exc))
        runs.append(dict(input=path.name, route=route, size=size, fine=fine, **row))
        out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")

    if len(sys.argv) > 2:
        # Measure the effect of subdivision at each selected background spacing.
        trained = json.loads(Path(sys.argv[2]).read_text())
        zone = trained["zone"]
        result["frozen"] = trained["frozen"]
        result["zone"] = zone
        cases = sorted({(row["input"], row["route"]) for row in trained["runs"]})
        with Job(parts=[name + route for name, route in cases]) as job:
            for name, route in cases:
                with job.part(name + route) as part:
                    size = trained["frozen"][route.split("-")[0]][0]
                    for repeat in range(3):
                        part.update(
                            repeat / 3, "Uniform background spacing", spacing=size, force=True
                        )
                        measure(CORPUS / name, route, size, None)
        return

    with Job(parts=["localize", "train", "validate"]) as job:
        with job.part("localize") as part:
            for i, zone in enumerate(("clamp", "bore", "shoulder")):
                part.update(i / 3, zone, force=True)
                result["localization"][zone] = meridian(3, lambda r, z: distance(zone, r, z) < 0.5)
            zone = max(result["localization"], key=result["localization"].get)
            result["zone"] = zone
        with job.part("train") as part:
            path = CORPUS / "stepped-sleeve.step"
            for i, (route, uniform) in enumerate((("revolution", 1.0), ("gmsh", 0.65))):
                scores = []
                for j, (size, fine) in enumerate((
                    (uniform, None),
                    (1.0, 0.45),
                    (1.25, 0.5),
                    (1.5, 0.45),
                )):
                    times = []
                    for repeat in range(3):
                        part.update((i * 12 + j * 3 + repeat) / 24, route, spacing=size, force=True)
                        measure(path, route, size, fine)
                        if runs[-1]["status"] == "accepted":
                            times.append(runs[-1]["total_s"])
                    if fine and len(times) == 3:
                        scores.append((median(times), size, fine))
                result["frozen"][route] = min(scores)[1:] if scores else (1.0, 0.45)
            out.write_text(json.dumps(result, indent=2) + "\n")
        with job.part("validate") as part:
            cases = [
                (p, route, size, fine)
                for p in sorted(CORPUS.glob("*stepped-sleeve.*"))
                if p.name != "stepped-sleeve.step"
                for route in (
                    ["revolution", "gmsh", "gmsh-sewn"]
                    if p.suffix == ".iges"
                    else ["revolution", "gmsh"]
                )
                for size, fine in (
                    (1.0 if route == "revolution" else 0.65, None),
                    result["frozen"][route.split("-")[0]],
                )
            ]
            for i, case in enumerate(cases * 3):
                part.update(i / (3 * len(cases)), case[0].name, spacing=case[2], force=True)
                measure(*case)


if __name__ == "__main__":
    main()
