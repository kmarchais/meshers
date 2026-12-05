# Copyright (c) 2026 Kevin Marchais

"""Compare stress in a narrow twin-bore ligament under through-thickness-uniform tension."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from time import perf_counter

import gmsh
import numpy as np
from cad_notch_fedoo import _tet_solution_at  # ruff: ignore[import-private-name] - verified Tet4 probe owners.
from convergence import _conjugate_gradient  # ruff: ignore[import-private-name] - same CG as the corpus.
from pueue_progress import Job
from scipy.sparse.linalg import spsolve
from scipy.stats import qmc
from skfem import Basis, ElementTriP2, ElementVector, MeshTri, MeshTri2, asm
from skfem.models.elasticity import linear_elasticity
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from vtkmodules.vtkCommonCore import reference as vtk_ref
from vtkmodules.vtkCommonCore import vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData, vtkStaticCellLocator

from demos.solver import cad_tube

YOUNG = 1000.0
STRAIN = 0.001
DIMENSIONS = np.array([38.0, 24.0, 8.0])
CENTERS = np.array([[12.0, 11.0], [22.5, 12.5]])
RADII = np.array([5.2, 4.8])
SEPARATION = CENTERS[1] - CENTERS[0]
ALONG = SEPARATION / np.linalg.norm(SEPARATION)
ACROSS = np.array([-ALONG[1], ALONG[0]])
BRIDGE = (CENTERS[0] + ALONG * RADII[0] + CENTERS[1] - ALONG * RADII[1]) / 2
P2 = ElementTriP2()
XYZ_TOL = 1e-8
INSET_MM = 0.08
INVERSE_TOL_MM = 1e-11
RESIDUAL_LIMIT = 1e-9


def _probes() -> tuple[np.ndarray, np.ndarray]:
    s, t, z = qmc.Sobol(3, scramble=True, seed=61689).random_base2(11).T
    whole = np.column_stack((
        INSET_MM + s * (DIMENSIONS[0] - 2 * INSET_MM),
        INSET_MM + t * (DIMENSIONS[1] - 2 * INSET_MM),
    ))
    clearance = np.linalg.norm(whole[:, None, :] - CENTERS, axis=2) - RADII
    keep = (clearance > INSET_MM).all(axis=1)
    bridge = BRIDGE + (0.40 * (s - 0.5))[:, None] * ALONG + (1.2 * (t - 0.5))[:, None] * ACROSS
    xyz = np.vstack((
        np.column_stack((whole[keep], z[keep] * DIMENSIONS[2])),
        np.column_stack((bridge, z * DIMENSIONS[2])),
    ))
    return xyz, np.arange(len(xyz)) >= keep.sum()


def _reference_mesh(  # ruff: ignore[too-many-locals] - keep OCC and its mesh translation together.
    size: float,
) -> tuple[MeshTri, MeshTri2]:
    gmsh.initialize(readConfigFiles=False)
    try:
        for option, value in {
            "General.Terminal": 0,
            "General.NumThreads": 1,
            "Mesh.RandomSeed": 1,
            "Mesh.Algorithm": 6,
            "Mesh.MeshSizeMin": size / 6,
            "Mesh.MeshSizeMax": size,
            "Mesh.MeshSizeFromCurvature": 0,
            "Mesh.MeshSizeExtendFromBoundary": 0,
            "Mesh.MeshSizeFromPoints": 0,
        }.items():
            gmsh.option.setNumber(option, value)
        occ = gmsh.model.occ
        base = occ.addRectangle(0, 0, 0, *DIMENSIONS[:2])
        disks = [(2, occ.addDisk(x, y, 0, r, r)) for (x, y), r in zip(CENTERS, RADII, strict=True)]
        occ.cut([(2, base)], disks)
        occ.synchronize()
        sizing = gmsh.model.mesh.field
        f = sizing.add("MathEval")
        x, y = BRIDGE
        sizing.setString(f, "F", f"{size}*Min(1,1/6+Sqrt((x-{x})^2+(y-{y})^2)/10)")
        sizing.setAsBackgroundMesh(f)
        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.setOrder(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        kinds, _, elements = gmsh.model.mesh.getElements(2)
        if list(kinds) != [9]:
            msg = "Reference requires six-node triangles"
            raise ValueError(msg)
        order = np.argsort(tags)
        tri = order[np.searchsorted(tags[order], elements[0])].reshape(-1, 6)
        xy = xyz.reshape(-1, 3)[:, :2]
    finally:
        gmsh.finalize()
    corners, compressed = np.unique(tri[:, :3], return_inverse=True)
    linear = MeshTri(xy[corners].T, compressed.reshape(-1, 3).T, sort_t=False)
    template = MeshTri2.from_mesh(linear)
    quadratic_xy = np.empty_like(template.p)
    quadratic_xy[:, template.dofs.element_dofs] = xy[tri.T].transpose(2, 0, 1)
    quadratic = MeshTri2(quadratic_xy, linear.t, sort_t=False)
    return linear, quadratic


def _basis_at(local: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    rows = [P2.lbasis(local.T, k) for k in range(6)]
    return np.stack([u for u, _ in rows], axis=1), np.stack([d.T for _, d in rows], axis=1)


def _reference_stress(
    linear: MeshTri,
    mesh: MeshTri2,
    values: np.ndarray,
    sample: np.ndarray,
) -> np.ndarray:
    owners = linear.element_finder()(*sample.T)
    ids = mesh.dofs.element_dofs.T[owners]
    coordinates = mesh.p.T[ids]
    local = np.full((len(ids), 2), 1 / 3)
    for _ in range(8):
        shape, gradient = _basis_at(local)
        error = np.einsum("ni,nij->nj", shape, coordinates) - sample
        jac = np.einsum("nia,nib->nab", coordinates, gradient)
        if abs(error).max() < INVERSE_TOL_MM:
            break
        local -= np.linalg.solve(jac, error[..., None])[..., 0]
    else:
        msg = "Quadratic inverse did not locate the reference stress points"
        raise ValueError(msg)
    if local.min() < -XYZ_TOL or local.sum(axis=1).max() > 1 + XYZ_TOL:
        msg = "A reference probe moved outside its curved triangle"
        raise ValueError(msg)
    physical = np.einsum("nia,nib->nab", values[ids], gradient) @ np.linalg.inv(jac)
    stress = np.zeros((len(ids), 3, 3))
    stress[:, :2, :2] = YOUNG / 2 * (physical + physical.transpose(0, 2, 1))
    return stress


def _reference(  # ruff: ignore[too-many-locals] - one independent reference solve.
    size: float,
    output: Path,
) -> dict:
    start = perf_counter()
    linear, quadratic = _reference_mesh(size)
    basis = Basis(quadratic, ElementVector(P2), intorder=6)
    if np.min(basis.mapping.detDF(basis.X)) <= 0:
        msg = "Nonpositive sampled reference Jacobian"
        raise ValueError(msg)
    matrix = asm(linear_elasticity(Lambda=0, Mu=YOUNG / 2), basis)
    indexes = np.array(basis.split_indices()).T
    height = quadratic.p[1]
    near = np.isclose(height, 0, rtol=0, atol=XYZ_TOL)
    far = np.isclose(height, DIMENSIONS[1], rtol=0, atol=XYZ_TOL)
    fixed = indexes[near | far].ravel()
    free = np.ones(basis.N, dtype=bool)
    free[fixed] = False
    u = np.zeros(basis.N)
    u[indexes[far, 1]] = DIMENSIONS[1] * STRAIN
    rhs = -(matrix @ u)[free]
    reduced = matrix[free][:, free]
    answer = spsolve(reduced, rhs)
    residual = float(np.linalg.norm(reduced @ answer - rhs) / np.linalg.norm(rhs))
    if residual > RESIDUAL_LIMIT:
        msg = "Reference equilibrium residual exceeds its tolerance"
        raise ValueError(msg)
    u[free] = answer
    energy = float(u @ (matrix @ u) / 2 * DIMENSIONS[2])
    sample, bridge = _probes()
    sigma = _reference_stress(linear, quadratic, u[indexes], sample[:, :2])
    np.savez(output, stress=sigma, energy_Nmm=energy)
    return {
        "size_mm": size,
        "triangles": linear.nelements,
        "free_dofs": int(free.sum()),
        "energy_Nmm": energy,
        "bridge_mean_MPa": float(sigma[bridge, 1, 1].mean()),
        "relative_residual": residual,
        "seconds": perf_counter() - start,
    }


def _planes(
    points: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    patches, ids = {}, {}
    for name, axis, level in (("clamp", 1, 0), ("pull", 1, DIMENSIONS[1]), ("roller", 2, 0)):
        subsets = [(int(tag), np.unique(faces[tags == tag])) for tag in np.unique(tags)]
        matches = [
            (tag, nodes)
            for tag, nodes in subsets
            if np.allclose(points[nodes, axis], level, rtol=0, atol=XYZ_TOL)
        ]
        if len(matches) != 1:
            msg = f"Expected exactly one solver-read face for {name}"
            raise ValueError(msg)
        ids[name], patches[name] = matches[0]
    return patches, ids


def _bore_locator(
    points: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    center: np.ndarray,
    radius: float,
) -> tuple[vtkStaticCellLocator, int]:
    matches = [
        int(tag)
        for tag in np.unique(tags)
        if np.allclose(
            np.linalg.norm(points[faces[tags == tag], :2] - center, axis=-1),
            radius,
            atol=XYZ_TOL,
            rtol=0,
        )
    ]
    if len(matches) != 1:
        msg = "Expected one solver-read cylindrical wall per bore"
        raise ValueError(msg)
    tag = matches[0]
    vertices = vtkPoints()
    vertices.SetData(numpy_to_vtk(points, deep=True))
    triangles = vtkCellArray()
    triangles.SetData(
        3,
        numpy_to_vtkIdTypeArray(faces[tags == tag].astype(np.int64).ravel(), deep=True),
    )
    poly = vtkPolyData()
    poly.SetPoints(vertices)
    poly.SetPolys(triangles)
    locator = vtkStaticCellLocator()
    locator.SetDataSet(poly)
    locator.BuildLocator()
    return locator, tag


def _ligament_gap(points: np.ndarray, faces: np.ndarray, tags: np.ndarray) -> dict:
    """Measure the centerline clearance between the labelled bore walls at nine heights.

    Returns:
        The CAD gap and the range of measured mesh gaps in millimetres.

    Raises:
        ValueError: A centerline segment misses either wall.
    """
    a, b = [_bore_locator(points, faces, tags, p, r) for p, r in zip(CENTERS, RADII, strict=True)]
    gaps = []
    for z in np.linspace(0.05, DIMENSIONS[2] - 0.05, 9):
        begin, end = [(*p, z) for p in CENTERS]
        t1, t2 = vtk_ref(0.0), vtk_ref(0.0)
        for locator, t in ((a[0], t1), (b[0], t2)):
            if not locator.IntersectWithLine(
                begin,
                end,
                XYZ_TOL,
                t,
                [0.0] * 3,
                [0.0] * 3,
                vtk_ref(0),
            ):
                msg = "A ligament centerline missed a tagged bore wall"
                raise ValueError(msg)
        gaps.append((float(t2) - float(t1)) * np.linalg.norm(SEPARATION))
    return {
        "cad_ligament_mm": float(np.linalg.norm(SEPARATION) - RADII.sum()),
        "min_sampled_ligament_mm": min(gaps),
        "max_sampled_ligament_mm": max(gaps),
        "bore_face_tags": [a[1], b[1]],
    }


def solve(  # ruff: ignore[too-many-locals] - keep all measurements on this physical load.
    points: np.ndarray,
    cells: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    reference: Path,
) -> dict:
    """Evaluate the same tension load as the independent plane-strain reference.

    Returns:
        Energy, equilibrium, and sampled stress errors with assembly and solve costs.
    """
    gap = _ligament_gap(points, faces, tags)
    start = perf_counter()
    patches, ids = _planes(points, faces, tags)
    matrix, _ = cad_tube._stiffness(points, cells, young=YOUNG, poisson=0)  # ruff: ignore[private-member-access] - shared Tet4 stiffness.
    u = np.zeros(3 * len(points))
    ends = np.r_[patches["clamp"], patches["pull"]]
    fixed = np.r_[(3 * ends[:, None] + [0, 1]).ravel(), 3 * patches["roller"] + 2]
    free = np.ones(len(u), dtype=bool)
    free[fixed] = False
    u[3 * patches["pull"] + 1] = DIMENSIONS[1] * STRAIN
    reduced = matrix[free][:, free]
    rhs = -(matrix @ u)[free]
    assembled = perf_counter()
    u[free], iterations, residual = _conjugate_gradient(reduced, rhs)
    done = perf_counter()
    energy = float(u @ (matrix @ u) / 2)
    sample, bridge = _probes()
    _, gradient, _ = _tet_solution_at(points, cells, u.reshape(-1, 3), sample)
    stress = YOUNG / 2 * (gradient + gradient.swapaxes(1, 2))
    with np.load(reference) as ref:
        exact = ref["stress"]
        energy_error = float(abs(energy / ref["energy_Nmm"] - 1))
    return {
        **gap,
        "energy_Nmm": energy,
        "relative_energy_error": energy_error,
        "free_dofs": int(free.sum()),
        "iterations": iterations,
        "relative_residual": residual,
        "assembly_s": assembled - start,
        "solve_s": done - assembled,
        "solver_face_tags": ids,
        "bridge_mean_MPa": float(stress[bridge, 1, 1].mean()),
        "reference_bridge_mean_MPa": float(exact[bridge, 1, 1].mean()),
        "bridge_stress_rms": float(
            np.linalg.norm((stress - exact)[bridge]) / np.linalg.norm(exact[bridge]),
        ),
        "whole_stress_rms": float(
            np.linalg.norm((stress - exact)[~bridge]) / np.linalg.norm(exact[~bridge]),
        ),
    }


def main() -> None:
    """Refine the independent plane-strain reference and cache the sampled stresses."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    steps = (0.60, 0.40, 0.27)
    labels = [f"Tri6 spacing {h:g} mm" for h in steps]
    records = []
    with Job(parts=labels) as job:
        for label, h in zip(labels, steps, strict=True):
            with job.part(label) as part:
                part.update(0, label, size=h, force=True)
                name = f"plane-{h:g}.npz"
                row = _reference(h, args.output / name)
                records.append({"file": name, **row})
                part.update(1, "Independent pressure-free tension reference", dofs=row["free_dofs"])
            job.result(label, dofs=row["free_dofs"], energy=row["energy_Nmm"])
    (args.output / "reference.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
