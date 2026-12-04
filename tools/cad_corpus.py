# Copyright (c) 2026 Kevin Marchais

"""Compare STEP and IGES solids against their trimmed Open CASCADE faces."""

from __future__ import annotations

import argparse
import contextlib
import importlib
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
from meshers._cad_import import _parts, _read_shape, index_shapes, read_solid  # ruff: ignore[import-private-name] - same STEP reader and face numbering as generate_cad.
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
from tools.cad_benchmark import _configuration, _digest, _gmsh_arrays, _positive

if TYPE_CHECKING:
    from meshers.cad import CadMethod
    from numpy.typing import NDArray
    from OCP.TopoDS import TopoDS_Face, TopoDS_Shape

MANIFEST = benchmark.CAD / "corpus" / "SHA256SUMS"
MODELS = {
    name: digest
    for line in MANIFEST.read_text(encoding="utf-8").splitlines()
    for digest, name in [line.split()]
}
ROUTES = ("gmsh-delaunay", "gmsh-hxt", "meshers")
METHODS: dict[str, CadMethod] = {
    "meshers": "prism",
    "meshers-mapped": "mapped",
    "meshers-annular": "annular",
    "meshers-polyhedral": "polyhedral",
    "meshers-revolution": "revolution",
}
DIVISIONS = 12
RELATIVE_VOLUME_LIMIT = 0.01
RELATIVE_DISTANCE_LIMIT = 0.01
TIMEOUT_SECONDS = 120
UNSUPPORTED_PRISM = {
    "A prism requires planar caps and planar or cylindrical walls",
    "A right prism requires planar caps and planar or cylindrical walls",
    "Expected a prism with matching caps and one full-height wall per profile edge",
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
            path = Path(str(wheel.locate_file(entry)))
            digest = _digest(path)
            names.setdefault(digest, []).append(name)
            if name in MODELS and digest == MODELS[name]:
                paths[name] = path
    if paths.keys() != MODELS.keys():
        msg = "Pinned corpus file missing or SHA-256 mismatch"
        raise ValueError(msg)
    return paths, names


def _inspect(path: Path, *, allow_cavities: bool = False) -> dict:
    shape = _read_shape(path)
    input_parts = Counter(part.ShapeType().name.removeprefix("TopAbs_") for part in _parts(shape))
    sewn = False
    sewing_error = None
    if input_parts and input_parts.keys() <= {"FACE", "SHELL"}:
        try:
            shape, _ = read_solid(path, allow_cavities=allow_cavities)
            sewn = True
        except ValueError as exc:
            sewing_error = str(exc)
    return {
        "input_parts": dict(input_parts),
        "sewn_for_reference": sewn,
        "sewing_error": sewing_error,
        **_inspect_shape(shape),
    }


def _inspect_shape(shape: TopoDS_Shape) -> dict:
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
    edges = index_shapes(shape, TopAbs_EDGE)
    degenerate = sum(BRep_Tool.Degenerated_s(TopoDS.Edge_s(edge)) for edge in edges)
    face_wires = [len(index_shapes(face, TopAbs_WIRE)) for face in faces]
    return {
        "parts": dict(parts),
        "vertices": vertices,
        "edges": len(edges),
        "degenerate_edges": degenerate,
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
        "boundary_euler_characteristic": vertices
        - (len(edges) - degenerate)
        + sum(2 - n for n in face_wires),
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
    probes = [
        BRep_Tool.Pnt_s(TopoDS.Vertex_s(v)).Coord() for v in index_shapes(face, TopAbs_VERTEX)
    ]
    for u in np.linspace(patch.FirstUParameter(), patch.LastUParameter(), 9):
        for v in np.linspace(patch.FirstVParameter(), patch.LastVParameter(), 9):
            state = BRepClass_FaceClassifier(face, gp_Pnt2d(u, v), 1e-8).State()
            if state in {TopAbs_IN, TopAbs_ON}:
                probes.append(patch.Value(u, v).Coord())
    for item in index_shapes(face, TopAbs_EDGE):
        edge = TopoDS.Edge_s(item)
        if BRep_Tool.Degenerated_s(edge):
            continue
        curve = BRepAdaptor_Curve(edge)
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
    distance = BRepExtrema_DistShapeShape()
    distance.LoadS2(face)
    for xyz in samples:
        vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*xyz)).Vertex()
        distance.LoadS1(vertex)
        if not distance.Perform():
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


def _audit(path: Path, cad: dict, arrays: tuple[NDArray, ...]) -> dict:  # ruff: ignore[too-many-locals] - keep measurements beside their acceptance criteria.
    points, tets, skin, tags = arrays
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


def _worker(path: Path, expected_digest: str, route: str, output: Path, divisions: float) -> None:
    if _digest(path) != expected_digest:
        msg = "CAD file changed after it was inventoried"
        raise ValueError(msg)
    cad = _inspect(path)
    if route == "inventory":
        output.write_text(json.dumps({"status": "ok", **cad}, allow_nan=False), encoding="utf-8")
        return
    if not cad["eligible"]:
        msg = "Comparison requires one valid closed solid with no loose geometry"
        raise ValueError(msg)
    size = cad["max_extent_mm"] / divisions
    if route in METHODS:
        start = time.perf_counter()
        try:
            mesh = generate_cad(path, size=size, method=METHODS[route])
        except ValueError as exc:
            status = "unsupported" if str(exc) in UNSUPPORTED_PRISM else "rejected"
            output.write_text(
                json.dumps({"status": status, "reason": str(exc)}),
                encoding="utf-8",
            )
            return
        if mesh.diagnostics.get("backend") != f"cad-{METHODS[route]}":
            msg = "Unexpected Meshers CAD backend"
            raise ValueError(msg)
        arrays = mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags
    else:
        import gmsh  # ruff: ignore[import-outside-top-level] - load only in a Gmsh worker.

        start = time.perf_counter()
        arrays = _gmsh_arrays(gmsh, path, size, route)
    row = {"import_to_array_seconds": time.perf_counter() - start}
    row.update(_audit(path, cad, arrays))
    output.write_text(json.dumps(row, allow_nan=False), encoding="utf-8")


def _run(path: Path, digest: str, route: str, divisions: float) -> dict:
    with tempfile.TemporaryDirectory() as folder:
        result = Path(folder) / "row.json"
        try:
            completed = subprocess.run(  # ruff: ignore[subprocess-without-shell-equals-true] - fixed interpreter and separate arguments.
                [
                    sys.executable,
                    "-m",
                    "tools.cad_corpus",
                    "_worker",
                    str(path),
                    digest,
                    route,
                    str(result),
                    str(divisions),
                ],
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
                "reason": error
                .replace(str(path), path.name)
                .replace(sys.prefix, "<env>")
                .replace(str(Path.home()), "<home>"),
            }
        return json.loads(result.read_text(encoding="utf-8"))


def _inventory(path: Path, names: dict[str, list[str]]) -> dict:
    digest = _digest(path)
    geometry = _run(path, digest, "inventory", DIVISIONS)
    geometry["inventory_status"] = geometry.pop("status")
    if geometry["inventory_status"] != "ok":
        geometry["import_error"] = geometry.pop("reason", "CAD inventory timed out")
        geometry["eligible"] = False
    return {"sha256": digest, "wheel_paths": sorted(names.get(digest, [])), **geometry}


def _arguments() -> tuple[argparse.Namespace, dict[str, Path], dict[str, list[str]]]:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--case", nargs="+", choices=list(MODELS))
    source.add_argument(
        "--input",
        nargs="+",
        type=Path,
        help="Local STEP or IGES files, recorded by basename and SHA-256.",
    )
    parser.add_argument(
        "--divisions",
        type=_positive,
        default=DIVISIONS,
        help="Set the target spacing to the longest CAD extent divided by this value.",
    )
    parser.add_argument("--route", nargs="+", choices=(*ROUTES[:2], *METHODS), default=ROUTES)
    parser.add_argument("--inventory-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.input:
        if any(not p.is_file() for p in args.input):
            parser.error("every --input must be a readable file")
        paths = {p.name: p.resolve() for p in args.input}
        if len(paths) != len(args.input):
            parser.error("--input files must have distinct basenames")
        names = {}
    else:
        paths, names = _wheel_files()
    return args, paths, names


def _compare(path: Path, model: dict, route: str, divisions: float) -> dict:
    if "import_error" in model:
        return {"status": "import_error", "reason": model["import_error"]}
    if not model["eligible"]:
        return {"status": "outside_single_solid_scope"}
    return _run(path, model["sha256"], route, divisions)


def main() -> None:
    """Inventory the inputs, then run each selected route in a fresh process."""
    if sys.argv[1:2] == ["_worker"]:
        _worker(Path(sys.argv[2]), sys.argv[3], sys.argv[4], Path(sys.argv[5]), float(sys.argv[6]))
        return
    args, paths, names = _arguments()
    selected = args.case or list(paths)
    models: dict[str, dict] = {}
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
            "models": selected,
            "routes": args.route,
            "inventory_only": args.inventory_only,
            "worker_timeout_seconds": TIMEOUT_SECONDS,
        },
        "size_divisions_of_max_extent": args.divisions,
        "relative_volume_limit": RELATIVE_VOLUME_LIMIT,
        "distance_limit_fraction_of_max_extent": RELATIVE_DISTANCE_LIMIT,
    }

    def save() -> None:
        temp = args.output.with_suffix(args.output.suffix + ".tmp")
        temp.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        temp.replace(args.output)

    args.output.parent.mkdir(exist_ok=True, parents=True)
    save()
    cases = [(name, route) for name in selected for route in args.route if not args.inventory_only]
    progress = contextlib.nullcontext()
    if os.getenv("PUEUE_WORKER_ID"):
        progress = importlib.import_module("pueue_progress").Job(
            parts=[
                *(f"Inventory {name}" for name in paths),
                *(f"{name} {route}" for name, route in cases),
            ],
        )
    with progress as job:
        for name, path in paths.items():
            label = f"Inventory {name}"
            with job.part(label) if job else contextlib.nullcontext() as part:
                if part:
                    part.update(0, label, force=True)
                models[name] = _inventory(path, names)
            save()
        for name, route in cases:
            label = f"{name} {route}"
            model = models[name]
            size = model.get("max_extent_mm", 0) / args.divisions
            with job.part(label) if job else contextlib.nullcontext() as part:
                if part:
                    part.update(0, label, size_mm=size, force=True)
                record = _compare(paths[name], model, route, args.divisions)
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
