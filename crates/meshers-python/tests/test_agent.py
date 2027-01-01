# Copyright (c) 2026 Kevin Marchais

"""Check the native session and the same calls through an embedded tool registry."""

import json
from copy import deepcopy
from dataclasses import asdict, replace

import numpy as np
import pytest
from meshers import generate, partition_laguerre
from meshers.agent import Session, bundle, register, register_generation, register_surface
from meshers.objectives import SolverObjective, snapshot_key


@pytest.fixture
def model():
    return {
        "version": 1,
        "revision": 7,
        "length_unit": "mm",
        "points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -2]],
        "cells": [[0, 1, 2, 3], [1, 0, 2, 4]],
        "cell_ids": [99, 14],
        "node_ids": [40, 30, 20, 10, 0],
        "selection": [14],
        "tags": [1] * 6,
        "analysis": {
            "revision": 7,
            "load_case": "bend",
            "step": "static",
            "precision": "float64",
            "converged": True,
            "frame": "global",
            "stress_location": "raw_cell",
            "stress_unit": "MPa",
            "stress": [[14, (np.eye(3) * 2).tolist()], [99, np.eye(3).tolist()]],
            "displacement": [[i, [i, 0, 0]] for i in [0, 10, 20, 30, 40]],
            "free_tags": [1],
            "forces": [[10, [1, 0, 0]], [0, [-1, 0, 0]]],
            "force_unit": "N",
        },
        "fields": {"target": {"unit": "mm", "values": [0.5, 0.5]}},
    }


def test_resolution_includes_exact_threshold_and_counts_small_misses():
    points = []
    for x in range(0, 30, 3):
        points.extend([[x, 0, 0], [x + 1, 0, 0], [x, 1, 0], [x, 0, 1]])
    points[-2][1], points[-1][2] = 2, 0.5
    data = {
        "version": 1,
        "revision": 0,
        "length_unit": "mm",
        "points": points,
        "cells": np.arange(40).reshape(-1, 4).tolist(),
    }
    result = Session(data).call("resolution", edge_limit=1.5, min_volume_fraction=0.9)
    assert result["passed"]
    assert result["inside"]["volume"] == pytest.approx(10 / 6)
    points[-1][2] = 1e-18
    assert not Session(data).call("resolution", edge_limit=1.5, min_volume_fraction=1)["passed"]


def test_bound_fields(model):
    session = Session(model)
    report = session.call("inspect", region={"picked": True})
    assert report["quality"]["selected"] == 1
    assert report["neighbor_quality"]["selected"] == 1
    assert report["analysis"]["balance"]["moment"] == [0, 3, 0]
    assert session.call("evaluate", metric="displacement")["min"] == 40
    assert session.call("evaluate", metric="traction", region={"node": 0})["rms"] == pytest.approx(
        2,
    )
    assert session.call("evaluate", metric="size_ratio")["min"] == pytest.approx(2 ** (1 / 3))
    assert session.call("evaluate", metric={"ratio": ["size", {"field": "target"}]})[
        "min"
    ] == pytest.approx(2 * (1 / 6) ** (1 / 3))
    with pytest.raises(ValueError, match="units"):
        session.call("evaluate", metric={"ratio": ["size", "traction"]})
    with pytest.raises(ValueError, match="stale"):
        session.call("inspect", revision=4)
    assert session.call("snapshot")["points"] == model["points"]


def test_host(model):
    class Host:
        @staticmethod
        def add_tool(fn) -> None:
            tools[fn.__name__] = fn

    tools = {}
    session = Session(model)
    register(Host(), session)
    region = {"bounds": [[-1, -1, -1], [1, 1, 0]]}
    assert tools["inspect"](region) == session.call("inspect", region=region)
    assert tools["evaluate"]("traction", region)["covered"] == 1
    coverage = tools["resolution"](1.5, 0.4)
    assert coverage["inside"]["covered_cells"] == 1
    assert coverage["inside"]["volume_fraction"] == pytest.approx(1 / 3)
    assert not coverage["passed"]
    assert coverage["outside"]["volume_fraction"] is None
    local = tools["resolution"](1.5, 1, {"ids": [99]})
    assert local["passed"]
    assert local["outside"]["volume_fraction"] == 0
    assert not tools["resolution"](1.5, 0, {"ids": []})["passed"]
    with pytest.raises(ValueError, match="fraction"):
        tools["resolution"](1.5, 1.01)
    strict = tools["find"]("traction", below=2)
    assert strict["matched"] == 1
    assert strict["picked_matched"] == 0
    assert tools["find"]("traction", high=2)["matched"] == 2
    hit = tools["find"]("traction", low=2)
    assert hit["picked_matched"] == 1
    assert hit["matched"] == 1
    handle = {"handle": hit["regions"][0]["handle"]}
    assert tools["inspect"](handle)["quality"]["max_id"] == 14
    assert tools["find"]("traction", low=1)["count"] == 1
    with pytest.raises(ValueError, match="stale"):
        tools["inspect"](handle)
    model["materials"] = [3, 4]
    assert Session(model).call("find", metric="traction", range=[1, None])["count"] == 2


def test_result_integrity(model):
    partial = deepcopy(model)
    partial["analysis"]["stress"].pop()
    assert Session(partial).call("evaluate", metric="traction")["covered"] == 1
    for changes in (
        {"revision": 8},
        {"frame": "deformed"},
        {"stress_location": "averaged"},
        {"stress": model["analysis"]["stress"] * 2},
    ):
        with pytest.raises(ValueError, match=r"stale|raw cell|duplicate"):
            Session({**model, "analysis": {**model["analysis"], **changes}})
    with pytest.raises(ValueError, match="duplicate"):
        Session({**model, "cell_ids": [14, 14]})
    model["analysis"]["converged"] = False
    session = Session(model)
    assert not session.call("inspect")["analysis"]["converged"]
    with pytest.raises(ValueError, match="unconverged"):
        session.call("evaluate", metric="traction")


def test_generate():
    class Host:
        @staticmethod
        def add_tool(fn) -> None:
            tools[fn.__name__] = fn

    tools = {}
    previews = []
    register_generation(Host(), previews.append)
    result = tools["generate"]("gyroid", 8, 0.1, 100000)
    assert previews[0].call("inspect") == result["report"]
    assert previews[0].call("evaluate", metric="size")["covered"] > 0


def test_tangential_stress_on_free_wall(model):
    # A large hoop stress can coexist with exactly zero wall traction.
    model["faces"] = Session(model).call("snapshot")["faces"]
    model["tags"] = [1 if all(model["points"][i][0] == 0 for i in f) else 2 for f in model["faces"]]
    model["analysis"]["stress"] = [
        [i, np.diag([0, value, 0]).tolist()] for i, value in [(14, 3), (99, 1)]
    ]
    session = Session(model)
    report = session.call("evaluate", metric="traction")
    assert report["covered"] == 2
    assert report["rms"] == 0
    assert session.call("find", metric="traction", range=[0.1, None])["matched"] == 0


def repair_options(**options: object):
    return {
        "region": {"ids": [0], "rings": 1},
        "objective": "gamma",
        "target": 0.35,
        "max_cells": 16,
        "max_edits": 1,
        "search_budget": 500,
        **options,
    }


def star():
    return {
        "version": 1,
        "revision": 0,
        "length_unit": "mm",
        "points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.01, 0.01, 0.01], [0, 0, -1]],
        "cells": [[0, 1, 2, 4], [0, 3, 1, 4], [0, 2, 3, 4], [1, 3, 2, 4], [1, 0, 2, 5]],
        "materials": [1, 1, 1, 1, 2],
        "fields": {"target": {"unit": "mm", "values": [0.05] * 5}},
    }


def test_local_repair_and_undo():
    session = Session({**star(), "selection": [0, 1, 2, 3]})
    before = session.call("snapshot")
    options = repair_options(region={"picked": True})
    first = session.call("repair", options=options)
    report = session.call("repair", options=options)
    assert session.call("snapshot") == before
    assert report["moved_nodes"] == 1
    assert report["after"]["gamma"] > report["before"]["gamma"]
    with pytest.raises(ValueError, match="superseded"):
        session.call("apply", proposal=first["proposal"])
    token = report["proposal"]
    preview = session.call("candidate", proposal=token)
    assert preview["points"][:4] == before["points"][:4]
    assert preview["cells"] == before["cells"]
    assert session.call("compare", proposal=token) == report
    session.call("apply", proposal=token, accept_partial=True)
    assert session.call("snapshot") == preview
    assert preview["fields"] == {}
    for metric in ("size_ratio", {"neighbor_max": "size"}, "gamma"):
        assert session.call("values", metric=metric) == Session(preview).call(
            "values",
            metric=metric,
        )
    assert report["selection_preserved"]
    assert report["labels_preserved"]
    assert preview["selection"] == before["selection"]
    with pytest.raises(ValueError, match="stale"):
        session.call("undo", revision=0)
    session.call("undo")
    assert session.call("snapshot") == {**before, "revision": 2}


def test_fixed_shell_refine():
    session = Session(star())
    before = session.call("snapshot")
    options = repair_options(region={"node": 4}, objective="size", size_field="target")
    report = session.call("repair", options=options)
    assert report["added_nodes"] == 1
    token = report["proposal"]
    with pytest.raises(ValueError, match="partial"):
        session.call("apply", proposal=token)
    session.call("apply", proposal=token, accept_partial=True)
    after = session.call("snapshot")
    assert after["faces"] == before["faces"]
    i = after["cell_ids"].index(4)
    assert after["materials"][i] == 2
    assert after["cells"][i] == before["cells"][4]
    xyz = np.array(after["points"])[after["cells"]]
    v = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
    assert np.all(v > 0)
    assert v.sum() == pytest.approx(1 / 3)
    assert np.allclose(session.call("values", metric="size")["values"], np.cbrt(v))
    session.call("undo")
    assert session.call("snapshot") == {**before, "revision": 2}


def test_no_scope_creep():
    session = Session(star())
    before = session.call("snapshot")
    with pytest.raises(ValueError, match="material"):
        session.call("repair", options=repair_options())
    with pytest.raises(ValueError, match="no admissible"):
        session.call("repair", options=repair_options(region={"ids": [0]}))
    with pytest.raises(ValueError, match="budget"):
        session.call("repair", options=repair_options(max_cells=1))
    assert session.call("snapshot") == before


def test_reconnect():
    s = 3**0.5 / 2
    model = {
        "version": 1,
        "revision": 8,
        "length_unit": "mm",
        "points": [[1, 0, 0], [-0.5, s, 0], [-0.5, -s, 0], [0, 0, 0.25], [0, 0, -0.25]],
        "cells": [[0, 1, 2, 3], [1, 0, 2, 4]],
    }
    session = Session(model)
    result = session.call("repair", options=repair_options())
    assert result["removed_cells"] == 2
    assert result["added_cells"] == 3
    assert result["after"]["violations"] == 0
    session.call("apply", proposal=result["proposal"])
    assert session.call("inspect")["cells"] == 3


def test_host_transactions():
    class Host:
        @staticmethod
        def add_tool(fn) -> None:
            tools[fn.__name__] = fn

    tools = {}
    session = Session(star())
    register(Host(), session)
    assert "apply" not in tools
    register(Host(), session, edits=True, solve=lambda model: {"revision": model["revision"]})
    report = tools["repair"]({"node": 4}, "gamma", 0.35, 12)
    assert tools["compare"](report["proposal"]) == report
    assert tools["compare"](report["proposal"], rerun=True)["solver_check"]["after"] == {
        "revision": 1,
    }
    tools["apply"](report["proposal"], 0, accept_partial=True)
    assert tools["inspect"]()["revision"] == 1
    assert tools["undo"](1)["revision"] == 2


def test_edge_star_across_materials(model):
    session = Session({**model, "materials": [1, 2]})
    before = session.call("snapshot")
    with pytest.raises(ValueError, match="budget"):
        session.call("split", edges=[[40, 30]], max_cells=2)
    assert session.call("snapshot") == before
    proposal = session.call("split", edges=[[40, 30]], max_cells=4)
    session.call("apply", proposal=proposal["proposal"])
    out = session.call("snapshot")
    assert out["materials"] == [1, 1, 2, 2]
    assert out["tags"] == [1] * 8
    assert out["points"][-1] == [0.5, 0, 0]
    assert out["analysis"] is None
    xyz = np.array(out["points"])[out["cells"]]
    volume = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
    assert np.allclose(volume.reshape(2, 2).sum(axis=1), [1 / 6, 1 / 3])


def test_periodic_star():

    mesh = generate(
        "schwarz_p",
        cells=8,
        band=(-0.5, 0.5),
        periodic=(True, False, False),
        geometry_tolerance=0.1,
    )
    data = bundle(mesh, "unit")
    session = Session(data)
    node_map = dict(data["pairs"][0])
    face = next(f for f in data["faces"] if all(v in node_map for v in f))
    edges = [face[:2]]
    with pytest.raises(ValueError, match="coupled"):
        session.call("split", edges=edges, max_cells=100)
    preview = session.call("split", edges=edges, max_cells=100, coupled=True)
    session.call("apply", proposal=preview["proposal"])
    out = session.call("snapshot")
    assert len(out["pairs"][0]) == len(node_map) + 1
    a, b = out["pairs"][0][-1]
    assert np.array_equal(np.subtract(out["points"][b], out["points"][a]), [1, 0, 0])
    assert len(out["faces"]) == len(data["faces"]) + 4
    session.call("undo")
    assert session.call("snapshot")["pairs"] == data["pairs"]


def test_cylinder():
    data = {
        "version": 1,
        "revision": 0,
        "length_unit": "mm",
        "points": [[1, 0, 0], [0, 1, 0], [0, 0, 0], [0, 1, 1]],
        "cells": [[0, 1, 2, 3]],
        "faces": [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]],
        "tags": [1, 2, 3, 4],
        "cylinders": [
            {"origin": [0, 0, 0], "axis": [0, 0, 1], "radius": 1, "tag": 3, "tolerance": 1e-8},
        ],
    }
    session = Session(data)
    result = session.call("split", edges=[[0, 1]], max_cells=2)
    assert result["projected"] == 1
    next_mesh = session.call("candidate", proposal=result["proposal"])
    assert np.allclose(next_mesh["points"][-1], [2**-0.5, 2**-0.5, 0])
    assert sorted(next_mesh["tags"]) == [1, 2, 3, 3, 4, 4]
    assert session.call("snapshot")["cells"] == data["cells"]


def test_particle_interface():
    solid = generate(lambda x, _y, _z: x * 0 - 1, cells=4, optimize_passes=0)
    grains = partition_laguerre(solid, [[0.25, 0.5, 0.5], [0.75, 0.5, 0.5]])
    session = Session(bundle(grains, "mm"))
    face = grains.interfaces[0]
    result = session.call("split", edges=[face[:2].tolist()], max_cells=100)
    session.call("apply", proposal=result["proposal"])
    out = session.call("snapshot")
    interfaces = session.call("interfaces")["interfaces"]
    assert len(interfaces) > len(grains.interfaces)
    for f, labels in interfaces:
        assert labels == [0, 1]
        assert np.allclose(np.array(out["points"])[f, 0], 0.5)
    xyz = np.array(out["points"])[out["cells"]]
    vols = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
    assert np.allclose(np.bincount(out["materials"], weights=vols), [0.5, 0.5])


def test_surface_host():
    class Host:
        @staticmethod
        def add_tool(fn) -> None:
            tools[fn.__name__] = fn

    tools = {}
    previews = []
    surface = {
        "points": [[0.0, 0, 0], [1.0, 0, 0], [1.0, 1, 0], [0.0, 1, 0]],
        "triangles": [[0, 1, 2], [0, 2, 3]],
        "patches": [7, 11],
    }
    register_surface(Host(), surface, previews.append)
    report = tools["remesh_surface"](0.25)
    assert report["triangles"] > 2
    assert set(previews[0]["patches"]) == {7, 11}
    assert surface["patches"] == [7, 11]


def estimate(snapshot):
    return {
        "snapshot_key": snapshot_key(snapshot),
        "unit": "MPa",
        "errors": [1.0, 2.0] if len(snapshot["cells"]) == 2 else [0.4] * len(snapshot["cells"]),
        "free_dofs": 3 * len(snapshot["points"]),
        "converged": True,
    }


def test_solver_replay(model):
    session = Session(model)
    base = session.call("snapshot")
    policy = SolverObjective("MPa", 0.5, 4, 18, metric="volume_rms", edge_limit=3)
    request = {
        "snapshot_key": snapshot_key(base),
        "operation": "split",
        "parameters": {"edges": [[40, 30]], "max_cells": 4},
    }
    inputs = json.loads(json.dumps([base, request, asdict(policy)]))
    report = SolverObjective(**inputs[2]).replay(inputs[0], inputs[1], estimate)
    assert report["before"]["error"] == pytest.approx(3**0.5)
    assert report["before"]["worst_cell"] == 14
    assert report["before"]["failed"] == ["error"]
    assert report["after"]["passed"]
    assert report["after"]["resolution"]["inside"]["volume_fraction"] == 1
    assert session.call("snapshot") == base
    with pytest.raises(ValueError, match="request"):
        policy.replay({**base, "revision": 8}, request, estimate)
    with pytest.raises(ValueError, match="request"):
        policy.replay(base, {**request, "operation": "apply"}, estimate)
    tight = replace(policy, max_free_dofs=17, edge_limit=0.1)
    assert tight.replay(base, request, estimate)["after"]["failed"] == [
        "max_free_dofs",
        "resolution",
    ]
    too_many = replace(policy, max_cells=1)
    assert too_many.evaluate(base, lambda _: pytest.fail("over budget"))["failed"] == ["max_cells"]


@pytest.mark.parametrize(
    "change",
    [
        {"errors": [-1, 2]},
        {"errors": [1, np.nan]},
        {"errors": np.ma.array([0.0, 0.0], mask=[False, True])},
        {"errors": [1]},
        {"unit": "Pa"},
        {"converged": False},
        {"free_dofs": 1.5},
        {"snapshot_key": "stale"},
    ],
)
def test_invalid_solver_reports(model, change):
    snapshot = Session(model).call("snapshot")
    with pytest.raises(ValueError, match=r"Expected|snapshot"):
        SolverObjective("MPa", 3, 5, 20).evaluate(snapshot, lambda s: {**estimate(s), **change})


def test_volume_rms_promotes_low_precision_errors(model):
    model["points"][-1][2] = -1e-9
    snapshot = Session(model).call("snapshot")
    errors = np.array([1e-4, 1], dtype=np.float16)
    policy = SolverObjective("MPa", 5e-5, 4, 18, metric="volume_rms")
    report = policy.evaluate(snapshot, lambda s: {**estimate(s), "errors": errors})
    assert report["error"] == pytest.approx(((float(errors[0]) ** 2 + 1e-9) / (1 + 1e-9)) ** 0.5)
    assert report["failed"] == ["error"]


def test_guarded_commit(model):
    class Host:
        @staticmethod
        def add_tool(fn) -> None:
            tools[fn.__name__] = fn

    def solve(snapshot):
        return {**estimate(snapshot), "free_dofs": dofs}

    tools = {}
    session = Session(model)
    objective = SolverObjective("MPa", 0.5, 4, 18)
    with pytest.raises(ValueError, match="solve"):
        register(Host(), session, objective=objective)
    register(Host(), session, edits=True, solve=solve, objective=objective)
    token = tools["split"]([[40, 30]], 4)["proposal"]
    dofs = 18
    check = tools["compare"](token, rerun=True)["solver_check"]
    assert check["after"]["passed"]
    assert "errors" not in check["after"]
    dofs = 19
    with pytest.raises(ValueError, match="max_free_dofs"):
        tools["apply"](token, 7, accept_partial=True)
    assert session.revision == 7
    dofs = 18
    tools["apply"](token, 7)
    assert session.revision == 8
