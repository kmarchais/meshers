# Copyright (c) 2026 Kevin Marchais
"""End rotation on the notched solid, with an independent hex reference."""

import argparse
import importlib.metadata
import itertools
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import cad_notch_transfer as transfer
import numpy as np
from pueue_progress import Job
from scipy.sparse import diags
from scipy.sparse.linalg import cg, spsolve
from skfem import Basis, ElementHex2, ElementVector, FacetBasis, MeshHex, MeshHex2, asm
from skfem.models.elasticity import linear_elasticity

stress = transfer.stress
plate = stress.plate
SETTINGS = [transfer.SETTINGS[i] for i in (1, 0, 2, 3, 4, 5, 6)] + [
    ("prism", 1.3, 2),
    ("prism", 1.3, 4),
    ("prism", 1.3, 3),
    *transfer.SETTINGS[7:9],
]


def reference_solution(n, curved, solve_free):
    # Tensor coordinates walk the three outer rectangle edges, from (12,0)
    # to (0,0). Join each ray's circular intersection to its outer point.
    mesh = MeshHex.init_tensor(
        np.linspace(0, 3, 3 * n + 1), np.linspace(0, 1, n + 1), np.linspace(0, 4, (n + 1) // 2 + 1)
    )
    if curved:
        # Map every Q2 geometry node, including the notch midsides, from
        # parameter space. Cluster radial intervals near the traction-free wall.
        mesh = MeshHex2.from_mesh(mesh)
    t, r, _ = mesh.p.copy()
    if curved:
        r = r**1.5
    corners = np.array([[12, 0], [12, 8], [0, 8], [0, 0]])
    side = np.minimum(t.astype(int), 2)
    outer = corners[side] + (t - side)[:, None] * np.diff(corners, axis=0)[side]
    ray = outer - [4, 0]
    inner = [4, 0] + plate.RADIUS * ray / np.linalg.norm(ray, axis=1)[:, None]
    mesh.p[:2] = (inner + r[:, None] * (outer - inner)).T
    basis = Basis(mesh, ElementVector(ElementHex2()), intorder=4 if curved else 6)
    k = asm(linear_elasticity(Lambda=0, Mu=500), basis)
    x, _, z = basis.doflocs
    fixed = np.isclose(x, 0) | np.isclose(x, 12)
    u = np.zeros(basis.N)
    axial = basis.split_indices()[0]
    end = axial[np.isclose(x[axial], 12)]
    u[end] = 0.003 * (z[end] - 2)
    u[~fixed] = solve_free(k[~fixed][:, ~fixed], -(k @ u)[~fixed])
    return basis, u, float(u @ (k @ u) / 2)


def reference(n, curved=False):
    basis, u, energy = reference_solution(n, curved, spsolve)
    mesh = basis.mesh
    radial = np.linalg.norm(mesh.p[:2].T - [4, 0], axis=1)
    wall = np.flatnonzero(np.isclose(radial[mesh.facets], plate.RADIUS).all(axis=0))
    surface = FacetBasis(mesh, basis.elem, facets=wall, intorder=6)
    coords = np.moveaxis(surface.global_coordinates(), 0, -1)
    displacement = np.moveaxis(surface.interpolate(u), 0, -1)
    hoop = bending_stress(coords, displacement, surface.dx)
    return dict(hoop_MPa=hoop, n=n, dofs=int(basis.N), energy_Nmm=energy)


def bending_stress(x, u, area):
    # First thickness moment scaled to the outer-fiber value of a linear profile.
    density = stress.stress_integrand(x, u, notch=True)
    return float(np.sum(area * density * (x[..., 2] - 2)) * 1.5 / (2 * np.pi * plate.RADIUS))


def _solve_tet4(reduced, rhs):
    solution, info = cg(reduced, rhs, rtol=1e-10, atol=0, M=diags(1 / reduced.diagonal()))
    residual = float(np.linalg.norm(reduced @ solution - rhs) / np.linalg.norm(rhs))
    if info or not residual <= 2e-10:
        msg = f"Tet4 equilibrium solve failed: {info=}, {residual=}"
        raise ValueError(msg)
    return solution, residual


def solve(xyz, cells, faces, tags, supports, generation, bounds):
    forward, reverse, _ = plate._boundary_geometry(xyz, faces, tags, supports, notch_bounds=bounds)
    start = perf_counter()
    linear = cells.shape[1] == stress.tet.linear.TET_NODES
    if linear:
        k, minimum_volume = stress.tet.linear._stiffness(xyz, cells, young=1000, poisson=0)
        corners = xyz[cells]
        quality = dict(
            signed_solid_volume_mm3=float(np.linalg.det(corners[:, 1:] - corners[:, :1]).sum() / 6),
            minimum_signed_volume_mm3=minimum_volume,
        )
    else:
        k, quality = stress.tet._stiffness(xyz, cells, young=1000, poisson=0)
    assembly = perf_counter() - start
    fixed = np.zeros(len(xyz), dtype=bool)
    u = np.zeros_like(xyz)
    ends = {}
    for tag, support in enumerate(supports, 1):
        if isinstance(support, stress.gp_Cylinder) or abs(support.Axis().Direction().X()) < 0.99:
            continue
        nodes = np.unique(faces[tags == tag])
        x = round(support.Location().X())
        assert x in (0, 12) and np.max(abs(xyz[nodes, 0] - x)) < 1e-8
        np.testing.assert_allclose([xyz[nodes, 2].min(), xyz[nodes, 2].max()], [0, 4], atol=1e-8)
        ends[x] = tag
        fixed[nodes] = True
        if x == 12:
            u[nodes, 0] = 0.003 * (xyz[nodes, 2] - 2)
    assert set(ends) == {0, 12}
    free = np.repeat(~fixed, 3)
    start = perf_counter()
    reduced = k[free][:, free]
    rhs = -(k @ u.ravel())[free]
    if linear:
        u.ravel()[free], quality["relative_residual"] = _solve_tet4(reduced, rhs)
    else:
        u.ravel()[free] = spsolve(reduced, rhs)
    solve_time = perf_counter() - start
    (wall_tag,) = [
        i for i, support in enumerate(supports, 1) if isinstance(support, stress.gp_Cylinder)
    ]
    wall = faces[tags == wall_tag]
    coords = xyz[wall]
    shape = stress.tet._TRI_BARY
    if linear:
        jac = coords[:, 1:] - coords[:, :1]
        areas = np.linalg.norm(np.cross(jac[:, 0], jac[:, 1]), axis=1) / 2
        area = areas[:, None] * stress.tet._TRI_WEIGHTS
    else:
        shape, deriv = stress.tet._shape(shape, stress.tet.TRI_EDGES)
        jac = np.einsum("fni,qnr->fqri", coords - coords[:, :1], deriv)
        area = (
            np.linalg.norm(np.cross(jac[:, :, 0], jac[:, :, 1]), axis=-1)
            * stress.tet._TRI_WEIGHTS
            / 2
        )
    hoop = bending_stress(shape @ coords, shape @ u[wall], area)
    volume_error = abs(quality["signed_solid_volume_mm3"] / (4 * (96 - np.pi * 1.5**2 / 2)) - 1)
    return dict(
        hoop_MPa=hoop,
        energy_Nmm=float(u.ravel() @ (k @ u.ravel()) / 2),
        generation_s=generation,
        assembly_s=assembly,
        solve_s=solve_time,
        end_tags=ends,
        cells=len(cells),
        nodes=len(xyz),
        free_dofs=int(free.sum()),
        forward_mm=max(forward.values()),
        reverse_mm=max(reverse.values()),
        volume_error=volume_error,
        peak_rss_bytes=stress.worker_peak_bytes(),
        **quality,
    )


def resolved(refs):
    if len(refs) != 4 or any("error" in row for row in refs):
        return False
    for key in ("energy_Nmm", "hoop_MPa"):
        changes = abs(np.diff([r[key] for r in refs]))
        if changes[-1] >= changes[-2] or changes[-1] / abs(refs[-1][key]) >= 0.005:
            return False
    return True


def assess(row, refs):
    for key in ("energy_Nmm", "hoop_MPa"):
        previous, finest = (record[key] for record in refs[-2:])
        row[key + "_budget"] = (abs(row[key] - finest) + abs(previous - finest)) / abs(finest)
    row["accepted"] = (
        row["energy_Nmm_budget"] <= 0.02
        and row["hoop_MPa_budget"] <= 0.02
        and max(row["forward_mm"], row["reverse_mm"]) <= 0.01
        and row["volume_error"] <= 0.001
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("case", nargs="*")
    args = parser.parse_args()
    levels = (3, 5, 7, 9)
    if args.case:
        if len(args.case) == 2:
            geometry, n = args.case
            row = reference(int(n), curved=geometry == "curved")
        else:
            shape, ext, index = args.case
            row = transfer.measure(
                shape, ext, int(index), args.holdout, settings=SETTINGS, solve=solve
            )
        args.output.write_text(json.dumps(row))
        return
    cases = list(itertools.product(("planar", "curved"), map(str, levels)))
    cases += list(
        itertools.product(
            ("original", "release", "holdout"), ("step", "iges"), map(str, range(len(SETTINGS)))
        )
    )
    data = dict(settings=SETTINGS, configuration=transfer.cad._configuration(), runs=[])
    config = data["configuration"]
    for field in ("gmsh_algorithm_3d", "gmsh_sweep"):
        config.pop(field)
    config["gmsh_options"].update(
        plate.IMPORT_OPTIONS, **{"Mesh.Algorithm3D": 1, "Mesh.ElementOrder": 2}
    )
    config["versions"]["scikit-fem"] = importlib.metadata.version("scikit-fem")
    data["curved_reference"] = []
    with tempfile.TemporaryDirectory() as folder, Job() as job:
        out = Path(folder) / "worker.json"
        for i, case in enumerate(cases):
            job.update(i / len(cases), " ".join(case), workers=i, force=True)
            try:
                subprocess.run(
                    [sys.executable, __file__, args.holdout, out, *case],
                    check=True,
                    timeout=160 if case[0] == "curved" else 100,
                    capture_output=True,
                )
                row = json.loads(out.read_text())
            except subprocess.CalledProcessError as e:
                row = dict(error=e.stderr.decode().splitlines()[-1])
            except subprocess.TimeoutExpired:
                row = dict(error="worker timeout")
            if case[0] == "curved":
                data["curved_reference"].append(row)
            elif case[0] == "planar":
                data["runs"].append(dict(case=[case[1]], **row))
            else:
                refs = data["curved_reference"]
                if "error" not in row and resolved(refs):
                    assess(row, refs)
                data["runs"].append(dict(case=case, **row))
            args.output.write_text(json.dumps(data, indent=2) + "\n")
        job.update(1, "Finished", workers=len(cases), force=True)


if __name__ == "__main__":
    main()
