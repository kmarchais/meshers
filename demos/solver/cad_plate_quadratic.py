# Copyright (c) 2026 Kevin Marchais

"""Compare Tet10 plate meshes under uniform axial extension at matched target spacings."""

# ruff: file-ignore[private-member-access, import-private-name] - reuse the CAD and solver audit helpers.
import argparse
import json
import multiprocessing
from pathlib import Path
from time import perf_counter
from types import ModuleType

import meshers
import numpy as np
from cad_torus_quadratic import reverse_distance
from OCP.BRep import BRep_Tool
from OCP.gp import gp_Cylinder
from OCP.TopAbs import TopAbs_VERTEX
from OCP.TopoDS import TopoDS
from pueue_progress import Job
from scipy.sparse.linalg import spsolve

from benchmarks.cad.metrics import _reverse_distance
from demos.solver import cad_tube_quadratic as tet
from demos.solver.solver_checks import require
from tools import cad_benchmark as cad
from tools.cad_reference.exchange import index_shapes, read_solid
from tools.cad_reference.profile import _support
from tools.cad_tetrahedron import worker_peak_bytes

AREA = 96 - 2.25 * np.pi
YOUNG = 1000.0
STRAIN = 0.001
DISTANCE_TOL = 0.01
RELATIVE_TOL = 0.001
RADIUS = 1.5
Z_AXIS = 2
IMPORT_OPTIONS = {
    "Geometry.OCCFixDegenerated": 0,
    "Geometry.OCCFixSmallEdges": 0,
    "Geometry.OCCFixSmallFaces": 0,
    "Geometry.OCCSewFaces": 0,
    "Geometry.OCCMakeSolids": 0,
}


def _boundary_geometry(  # ruff: ignore[too-many-locals]
    xyz: np.ndarray,
    faces: np.ndarray,
    tags: np.ndarray,
    supports: list,
    *,
    notch_bounds: dict | None = None,
) -> tuple:
    bary = np.array([(i, j, 6 - i - j) for i in range(7) for j in range(7 - i)]) / 6
    linear = faces.shape[1] == tet.linear.SPACE_DIM
    basis = bary if linear else tet._shape(bary, tet.TRI_EDGES)[0]
    reverse = {}
    notch = notch_bounds is not None
    center = [4, 0 if notch else 3]
    angle = (np.arange(37) + 0.31) * 2 * np.pi / 37
    if notch:
        angle = np.linspace(0, np.pi, 37)
    rim = center + RADIUS * np.column_stack((np.cos(angle), np.sin(angle)))
    errors = {}
    caps = {}
    for tag, support in enumerate(supports, 1):
        tri = faces[tags == tag]
        nodes = xyz[tri]
        samples = basis @ nodes
        if isinstance(support, gp_Cylinder):
            targets = np.vstack([
                np.column_stack((rim, np.full(len(rim), z))) for z in np.linspace(0, 4, 7)
            ])
            error = np.linalg.norm(samples[..., :2] - center, axis=-1) - RADIUS
            if notch:
                x, y = samples[..., 0] - center[0], samples[..., 1]
                error = np.where(y < 0, np.hypot(abs(x) - RADIUS, y), error)
        else:
            normal = np.array(support.Axis().Direction().Coord())
            error = (samples - support.Location().Coord()) @ normal
            axis = int(np.argmax(abs(normal)))
            grid = [np.linspace(0, extent, 9) for extent in (12, 8, 4)]
            grid[axis] = [support.Location().Coord()[axis]]
            targets = np.stack(np.meshgrid(*grid), axis=-1).reshape(-1, 3)
            if notch_bounds is not None and axis == 1 and np.isclose(grid[axis][0], 0):
                # The notch splits the front face into two separate rectangles.
                low, high = notch_bounds[tag]
                grid[0] = np.linspace(low, high, 9)
                targets = np.stack(np.meshgrid(*grid), axis=-1).reshape(-1, 3)
                x = samples[..., 0]
                error = np.hypot(error, x - np.clip(x, low, high))
            if axis == Z_AXIS:
                targets = targets[np.linalg.norm(targets[:, :2] - center, axis=1) >= RADIUS]
                targets = np.vstack((
                    targets,
                    np.column_stack((rim, np.full(len(rim), grid[2][0]))),
                ))
                # A cap sample inside the analytic bore also misses the trimmed cap.
                penetration = np.maximum(
                    0,
                    1.5 - np.linalg.norm(samples[..., :2] - center, axis=-1),
                )
                error = np.hypot(error, penetration)
                caps[round(support.Location().Z())] = np.unique(tri)
        reverse[tag] = (
            _reverse_distance(xyz, tri, targets)
            if linear
            else reverse_distance(xyz, tri, bary, samples, targets)
        )
        errors[tag] = float(np.max(np.abs(error)))
    return errors, reverse, caps


def _notch_bounds(path: Path) -> dict | None:
    bounds = None
    if path.stem == "notch":
        bounds = {}
        for tag, face in enumerate(read_solid(path)[1], 1):
            xs = [
                BRep_Tool.Pnt_s(TopoDS.Vertex_s(vertex)).X()
                for vertex in index_shapes(face, TopAbs_VERTEX)
            ]
            bounds[tag] = min(xs), max(xs)
    return bounds


def evaluate(path: Path, route: str, size: float) -> dict:  # ruff: ignore[too-many-locals]
    """Run one plate comparison.

    Returns:
        Mesh, geometry and elasticity measurements.
    """
    xyz, cells, faces, tags, supports, generation = plate_mesh(path, route, size)
    notch = path.stem == "notch"
    area = 96 - 0.5 * np.pi * RADIUS**2 if notch else AREA
    errors, reverse, caps = _boundary_geometry(
        xyz,
        faces,
        tags,
        supports,
        notch_bounds=_notch_bounds(path),
    )
    start = perf_counter()
    matrix, quality = tet._stiffness(xyz, cells, young=YOUNG, poisson=0.0)
    assembly = perf_counter() - start
    displacement = np.zeros((len(xyz), 3))
    fixed = np.zeros_like(displacement, dtype=bool)
    fixed[caps[0]] = True
    fixed[caps[4], 2] = True
    displacement[caps[4], 2] = 4 * STRAIN
    free = ~fixed.ravel()
    u = displacement.ravel()
    start = perf_counter()
    u[free] = spsolve(matrix[free][:, free], -(matrix @ u)[free])
    solve = perf_counter() - start
    reaction = (matrix @ u).reshape(-1, 3)[caps[4], 2].sum()
    reaction_error = abs(reaction / (area * YOUNG * STRAIN) - 1)
    volume_error = abs(quality["signed_solid_volume_mm3"] / (4 * area) - 1)
    accepted = (
        max(*errors.values(), *reverse.values()) <= DISTANCE_TOL
        and max(reaction_error, volume_error) <= RELATIVE_TOL
    )
    return dict(
        status="accepted" if accepted else "missed_target",
        generation_s=generation,
        assembly_s=assembly,
        solve_s=solve,
        nodes=len(xyz),
        cells=len(cells),
        free_dofs=int(free.sum()),
        face_sample_errors_mm=errors,
        reverse_face_witness_mm=reverse,
        peak_rss_bytes=worker_peak_bytes(),
        reaction_N=reaction,
        relative_reaction_error=reaction_error,
        relative_volume_error=volume_error,
        **quality,
    )


def plate_mesh(path: Path, route: str, size: float, refinement: float | None = None) -> tuple:
    """Read the pinned fixture and check the labelled quadratic exterior.

    Returns:
        Nodes, cells, faces, labels, supports and generation time.
    """
    require(cad._digest(path) == cad._hashes()[path.name], "Unexpected plate fixture")
    supports = [_support(face) for face in read_solid(path)[1]]
    start = perf_counter()
    if route == "prism":
        mesh = meshers.generate_cad(path, size=size, order=2, chord_tolerance=refinement)
        xyz, cells, faces, tags = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    else:

        def repair(gmsh: ModuleType) -> None:
            gmsh.model.occ.healShapes(
                tolerance=1e-7,
                fixDegenerated=False,
                fixSmallEdges=False,
                fixSmallFaces=False,
                sewFaces=True,
                makeSolids=True,
            )
            gmsh.model.occ.synchronize()

        def prepare(gmsh: ModuleType) -> None:
            if route == "gmsh-sewn":
                repair(gmsh)
            if refinement is not None:
                gmsh.option.setNumber("Mesh.MeshSizeMin", refinement)

                def local_size(
                    _dim: int,
                    _tag: int,
                    x: float,
                    y: float,
                    _z: float,
                    _lc: float,
                ) -> float:
                    distance = max(
                        0.0,
                        np.hypot(x - 4, y - (0 if path.stem == "notch" else 3)) - RADIUS,
                    )
                    return refinement + (size - refinement) * min(1.0, distance / RADIUS)

                gmsh.model.mesh.setSizeCallback(local_size)

        xyz, cells, faces, tags = tet.gmsh_quadratic(
            path,
            size,
            import_options=IMPORT_OPTIONS,
            prepare=prepare,
        )
    generation = perf_counter() - start
    faces, tags = tet.quadratic_exterior(xyz, cells, faces, tags)
    require(set(tags) == set(range(1, len(supports) + 1)), "Missing face labels")
    return xyz, cells, faces, tags, supports, generation


def main() -> None:
    """Write all attempted settings and hardware to a JSON snapshot."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fixture", choices=("plate", "notch"), default="plate")
    args = parser.parse_args()
    result = {
        "configuration": cad._configuration(),
        "inputs": {
            f"{args.fixture}.{ext}": cad._hashes()[f"{args.fixture}.{ext}"]
            for ext in ("step", "iges")
        },
        "gmsh_version": cad.GMSH_VERSION,
        "gmsh_options": {
            **cad.OPTIONS,
            **IMPORT_OPTIONS,
            "Mesh.ElementOrder": 2,
            "Mesh.Algorithm3D": 1,
        },
        "runs": [],
    }
    for script in (
        Path(__file__),
        Path(tet.__file__),
        Path(__file__).with_name("cad_torus_quadratic.py"),
    ):
        result["configuration"]["script_sha256"][f"demos/solver/{script.name}"] = cad._digest(
            script,
        )
    cases = [
        (cad.FIXTURES / f"{args.fixture}.{ext}", route, size)
        for ext in ("step", "iges")
        for route in ("prism", "gmsh", "gmsh-sewn")
        if ext == "iges" or route != "gmsh-sewn"
        for size in (2.0, 1.0)
    ]
    labels = [f"{p.name} {r} {s:g} mm" for p, r, s in cases]
    with Job(parts=labels) as job:
        for label, (path, route, size) in zip(labels, cases, strict=True):
            with job.part(label) as part:
                part.update(0, "Generate mesh and solve axial extension", size_mm=size, force=True)
                try:
                    with multiprocessing.get_context("spawn").Pool(1) as pool:
                        row = pool.apply_async(evaluate, (path, route, size)).get(240)
                except Exception as exc:  # ruff: ignore[blind-except] - retain unsupported imports and invalid cells.
                    row = {"status": "failed", "reason": str(exc)}
                result["runs"].append(dict(input=path.name, route=route, size_mm=size, **row))
                args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            job.result(label, accepted=int(row["status"] == "accepted"))


if __name__ == "__main__":
    main()
