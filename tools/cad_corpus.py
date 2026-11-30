# Copyright (c) 2026 Kevin Marchais

"""Compare single-solid STEP examples shipped in the Gmsh 4.15.2 wheel."""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import subprocess  # ruff: ignore[suspicious-subprocess-import] - isolate each native backend.
import sys
import tempfile
import time
from collections import Counter
from importlib.metadata import distribution
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from meshers import generate_cad
from meshers._cad_import import _parts, _read_shape, index_shapes  # ruff: ignore[import-private-name] - same STEP reader and face numbering as generate_cad.
from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepGProp import BRepGProp
from OCP.gp import gp_Pnt, gp_Pnt2d
from OCP.GProp import GProp_GProps
from OCP.TopAbs import (
    TopAbs_EDGE,
    TopAbs_FACE,
    TopAbs_IN,
    TopAbs_ON,
    TopAbs_SHELL,
    TopAbs_SOLID,
    TopAbs_VERTEX,
    TopAbs_WIRE,
)
from OCP.TopoDS import TopoDS

from benchmarks.cad.metrics import EDGES, _percentiles, _reverse_distance, _topology  # ruff: ignore[import-private-name] - same topology, quality and distance tests as the fixture study.
from tools import cad_benchmark as benchmark
from tools.cad_benchmark import _configuration, _digest, _gmsh_arrays

if TYPE_CHECKING:
    from numpy.typing import NDArray
    from OCP.TopoDS import TopoDS_Face

MANIFEST = benchmark.CAD / "corpus" / "SHA256SUMS"
MODELS = {
    name: digest
    for line in MANIFEST.read_text(encoding="utf-8").splitlines()
    for digest, name in [line.split()]
}
ROUTES = ("gmsh-delaunay", "gmsh-hxt", "meshers")
DIVISIONS = 12
RELATIVE_VOLUME_LIMIT = 0.01
RELATIVE_DISTANCE_LIMIT = 0.01
TIMEOUT_SECONDS = 120
UNSUPPORTED_PRISM = {
    "A right prism requires planar caps and planar or cylindrical walls",
    "Expected a right prism with matching caps and one full-height wall per profile edge",
    "The CAD profile requires straight or circular edges",
}


def _wheel_files() -> tuple[dict[str, Path], dict[str, list[str]]]:
    wheel = distribution("gmsh")
    if wheel.version != benchmark.GMSH_VERSION:
        msg = f"Expected gmsh {benchmark.GMSH_VERSION}, found {wheel.version}"
        raise ValueError(msg)
    paths, names = {}, {}
    for entry in wheel.files or ():
        _, marker, name = entry.as_posix().partition("share/doc/gmsh/")
        if marker and entry.suffix.lower() in {".step", ".stp"}:
            path = Path(wheel.locate_file(entry))
            digest = _digest(path)
            names.setdefault(digest, []).append(name)
            if name in MODELS and digest == MODELS[name]:
                paths[name] = path
    if paths.keys() != MODELS.keys():
        msg = "Pinned corpus file missing or SHA-256 mismatch"
        raise ValueError(msg)
    return paths, names


def _inspect(path: Path) -> dict:
    shape = _read_shape(path)
    solids = index_shapes(shape, TopAbs_SOLID)
    shells = index_shapes(shape, TopAbs_SHELL)
    faces = [TopoDS.Face_s(face) for face in index_shapes(shape, TopAbs_FACE)]
    parts = Counter(part.ShapeType().name.removeprefix("TopAbs_") for part in _parts(shape))
    closed = sum(BRep_Tool.IsClosed_s(shell) for shell in shells)
    valid = BRepCheck_Analyzer(shape).IsValid()
    volumes = []
    for solid in solids:
        properties = GProp_GProps()
        BRepGProp.VolumeProperties_s(solid, properties, Eps=1e-9, OnlyClosed=True)
        volumes.append(properties.Mass())
    bounds = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, bounds, useTriangulation=False, useShapeTolerance=False)
    box = np.array(bounds.Get()).reshape(2, 3)
    vertices = len(index_shapes(shape, TopAbs_VERTEX))
    edges = len(index_shapes(shape, TopAbs_EDGE))
    face_wires = [len(index_shapes(face, TopAbs_WIRE)) for face in faces]
    return {
        "parts": dict(parts),
        "vertices": vertices,
        "edges": edges,
        "wires": len(index_shapes(shape, TopAbs_WIRE)),
        "faces": len(faces),
        "shells": len(shells),
        "closed_shells": closed,
        "solids": len(solids),
        "valid_brep": valid,
        "surface_types": dict(
            Counter(
                BRepAdaptor_Surface(face).GetType().name.removeprefix("GeomAbs_") for face in faces
            ),
        ),
        "occ_signed_volumes_mm3": volumes,
        "bounding_box_mm": box.tolist(),
        "max_extent_mm": float(np.max(box[1] - box[0])),
        # Each trimmed parameter-space face contributes one disk minus its interior holes.
        "boundary_euler_characteristic": vertices - edges + sum(2 - n for n in face_wires),
        "eligible": bool(
            parts == {"SOLID": 1}
            and len(volumes) == 1
            and volumes[0] > 0
            and valid
            and closed == len(shells)
            and closed > 0,
        ),
    }


def _cad_probes(face: TopoDS_Face) -> NDArray:
    patch = BRepAdaptor_Surface(face)
    probes = []
    for u in np.linspace(patch.FirstUParameter(), patch.LastUParameter(), 9):
        for v in np.linspace(patch.FirstVParameter(), patch.LastVParameter(), 9):
            state = BRepClass_FaceClassifier(face, gp_Pnt2d(u, v), 1e-8).State()
            if state in {TopAbs_IN, TopAbs_ON}:
                probes.append(patch.Value(u, v).Coord())
    for edge in index_shapes(face, TopAbs_EDGE):
        curve = BRepAdaptor_Curve(TopoDS.Edge_s(edge))
        probes.extend(
            curve.Value(t).Coord()
            for t in np.linspace(curve.FirstParameter(), curve.LastParameter(), 9)
        )
    if not probes:
        msg = "Empty CAD face sample"
        raise ValueError(msg)
    return np.unique(probes, axis=0)


def _face_errors(face: TopoDS_Face, points: NDArray, surface: NDArray) -> dict:
    triangles = points[surface]
    samples = np.unique(
        np.vstack((
            triangles.reshape(-1, 3),
            ((triangles + np.roll(triangles, 1, axis=1)) / 2).reshape(-1, 3),
            triangles.mean(axis=1),
        )),
        axis=0,
    )
    maximum = 0.0
    for xyz in samples:
        vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*xyz)).Vertex()
        distance = BRepExtrema_DistShapeShape(vertex, face)
        if not distance.IsDone():
            msg = "OCC trimmed-face distance failed"
            raise ValueError(msg)
        maximum = max(maximum, distance.Value())
    probes = _cad_probes(face)
    return {
        "triangles": len(surface),
        "mesh_samples": len(samples),
        "cad_samples": len(probes),
        "mesh_to_cad_max_mm": maximum,
        "cad_to_mesh_max_mm": _reverse_distance(points, surface.astype(np.int64), probes),
    }


def _audit(path: Path, cad: dict, arrays: tuple) -> dict:  # ruff: ignore[too-many-locals] - keep measurements beside their acceptance criteria.
    points, tets, skin, tags = map(np.asarray, arrays)
    if (
        points.shape[1:] != (3,)
        or not np.isfinite(points).all()
        or tags.shape != (len(skin),)
        or not np.issubdtype(tags.dtype, np.integer)
    ):
        msg = "Invalid coordinates or boundary tags"
        raise ValueError(msg)
    for indices, width in ((skin, 3), (tets, 4)):
        if (
            indices.shape[1:] != (width,)
            or not len(indices)
            or not np.issubdtype(indices.dtype, np.integer)
            or indices.min() < 0
            or indices.max() >= len(points)
        ):
            msg = "Invalid Tri3 or Tet4 connectivity"
            raise ValueError(msg)
    p = points[tets]
    signed = np.linalg.det(p[:, 1:] - p[:, :1]) / 6
    edges2 = sum(np.sum((p[:, a] - p[:, b]) ** 2, axis=1) for a, b in EDGES)
    quality = 72 * np.sqrt(3) * signed / np.maximum(edges2, 1e-200) ** 1.5
    topology = _topology(tets, skin, signed)
    faces = {}
    for tag, face in enumerate(index_shapes(_read_shape(path), TopAbs_FACE), 1):
        subset = skin[tags == tag]
        if len(subset):
            faces[tag] = _face_errors(TopoDS.Face_s(face), points, subset)
    all_faces = set(tags.tolist()) == set(range(1, cad["faces"] + 1))
    orphan = len(points) - len(np.unique(tets))
    coincident = len(points) - len(np.unique(points, axis=0))
    nonpositive = int(np.count_nonzero(signed <= 0))
    valid = (
        all_faces
        and orphan == coincident == nonpositive == 0
        and topology["surface_matches_tetrahedral_boundary"]
        and topology["boundary_winding_mismatches"] == 0
        and topology["nonmanifold_tet_faces"] == 0
        and topology["inconsistent_interior_orientations"] == 0
        and topology["boundary_edges_with_incidence_other_than_two"] == 0
        and topology["boundary_euler_characteristic"] == cad["boundary_euler_characteristic"]
        and len(topology["component_signed_volumes_mm3"]) == 1
    )
    error = abs(float(signed.sum()) / cad["occ_signed_volumes_mm3"][0] - 1)
    worst = max(
        (max(r["mesh_to_cad_max_mm"], r["cad_to_mesh_max_mm"]) for r in faces.values()),
        default=None,
    )
    meets = (
        all_faces
        and worst is not None
        and worst <= RELATIVE_DISTANCE_LIMIT * cad["max_extent_mm"]
        and error <= RELATIVE_VOLUME_LIMIT
    )
    return {
        "status": "invalid_mesh" if not valid else ("ok" if meets else "outside_tolerance"),
        "nodes": len(points),
        "tetrahedra": len(tets),
        "boundary_triangles": len(skin),
        "orphan_nodes": orphan,
        "coincident_nodes": coincident,
        "nonpositive_tetrahedra": nonpositive,
        "all_face_tags_present": all_faces,
        "faces": faces,
        "mmg_quality": _percentiles(quality),
        "relative_volume_error": error,
        "sampled_two_sided_max_mm": worst,
        **topology,
    }


def _worker(model: str, route: str, output: Path) -> None:
    paths, _ = _wheel_files()
    path = paths[model]
    cad = _inspect(path)
    if not cad["eligible"]:
        msg = "Comparison requires one valid closed solid with no loose geometry"
        raise ValueError(msg)
    size = cad["max_extent_mm"] / DIVISIONS
    if route == "meshers":
        start = time.perf_counter()
        try:
            mesh = generate_cad(path, size=size, method="prism")
        except ValueError as exc:
            if str(exc) not in UNSUPPORTED_PRISM:
                raise
            output.write_text(
                json.dumps({"status": "unsupported", "reason": str(exc)}),
                encoding="utf-8",
            )
            return
        if mesh.diagnostics.get("backend") != "cad-prism":
            msg = "Expected the Meshers prismatic backend"
            raise ValueError(msg)
        arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    else:
        import gmsh  # ruff: ignore[import-outside-top-level] - load only in a Gmsh worker.

        start = time.perf_counter()
        arrays = _gmsh_arrays(gmsh, path, size, route)
    row = {"import_to_array_seconds": time.perf_counter() - start}
    row.update(_audit(path, cad, arrays))
    output.write_text(json.dumps(row, allow_nan=False), encoding="utf-8")


def _run(model: str, route: str) -> dict:
    with tempfile.TemporaryDirectory() as folder:
        result = Path(folder) / "row.json"
        try:
            completed = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed interpreter and separate arguments.
                [sys.executable, "-m", "tools.cad_corpus", "_worker", model, route, str(result)],
                cwd=benchmark.ROOT,
                env={**os.environ, **benchmark.THREADS},
                timeout=TIMEOUT_SECONDS,
                capture_output=True,
                text=True,
                errors="replace",
                check=False,
            )
        except subprocess.TimeoutExpired:
            return {"status": "timeout", "timeout_seconds": TIMEOUT_SECONDS}
        if completed.returncode:
            lines = completed.stderr.strip().splitlines()
            error = lines[-1] if lines else "Native worker exited"
            return {
                "status": "error",
                "exit_code": completed.returncode,
                "reason": error.replace(str(Path.home()), "<home>").replace(sys.prefix, "<env>"),
            }
        return json.loads(result.read_text(encoding="utf-8"))


def _inventory() -> dict:
    paths, names = _wheel_files()
    models = {}
    for name, digest in MODELS.items():
        try:
            geometry = _inspect(paths[name])
        except (ValueError, RuntimeError, OSError) as exc:
            geometry = {"eligible": False, "import_error": str(exc).replace(str(paths[name]), name)}
        models[name] = {"sha256": digest, "wheel_paths": sorted(names[digest]), **geometry}
    return models


def main() -> None:
    """Inventory the whole wheel, then run each selected route in a fresh process."""
    if sys.argv[1:2] == ["_worker"]:
        _worker(sys.argv[2], sys.argv[3], Path(sys.argv[4]))
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs="+", choices=list(MODELS), default=list(MODELS))
    parser.add_argument("--route", nargs="+", choices=ROUTES, default=ROUTES)
    parser.add_argument("--inventory-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    models = _inventory()
    config = _configuration()
    config["script_sha256"] = {
        str(path.relative_to(benchmark.ROOT).as_posix()): _digest(path)
        for path in (
            Path(__file__).resolve(),
            benchmark.CAD / "metrics.py",
            Path(benchmark.__file__),
            MANIFEST,
        )
    }
    rows = []
    output = {
        "configuration": config,
        "models": models,
        "runs": rows,
        "requested": {
            "models": args.case,
            "routes": args.route,
            "inventory_only": args.inventory_only,
            "worker_timeout_seconds": TIMEOUT_SECONDS,
        },
        "size_divisions_of_max_extent": DIVISIONS,
        "relative_volume_limit": RELATIVE_VOLUME_LIMIT,
        "distance_limit_fraction_of_max_extent": RELATIVE_DISTANCE_LIMIT,
    }

    def save() -> None:
        temp = args.output.with_suffix(args.output.suffix + ".tmp")
        temp.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        temp.replace(args.output)

    args.output.parent.mkdir(exist_ok=True, parents=True)
    save()
    if args.inventory_only:
        return
    cases = [(name, route) for name in args.case for route in args.route]
    progress = contextlib.nullcontext()
    if os.getenv("PUEUE_WORKER_ID"):
        from pueue_progress import Job  # ruff: ignore[import-outside-top-level] - queue hosts only.

        progress = Job(parts=[f"{name} {route}" for name, route in cases])
    with progress as job:
        for name, route in cases:
            label = f"{name} {route}"
            model = models[name]
            size = model.get("max_extent_mm", 0) / DIVISIONS
            with job.part(label) if job else contextlib.nullcontext() as part:
                if part:
                    part.update(0, label, size_mm=size, force=True)
                if "import_error" in model:
                    record = {"status": "import_error", "reason": model["import_error"]}
                elif not model["eligible"]:
                    record = {"status": "outside_single_solid_scope"}
                else:
                    record = _run(name, route)
            rows.append({"model": name, "route": route, "size_mm": size, **record})
            save()
            if job:
                job.result(
                    label,
                    accepted=int(record["status"] == "ok"),
                    tetrahedra=record.get("tetrahedra", 0),
                )


if __name__ == "__main__":
    main()
