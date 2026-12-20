# Copyright (c) 2026 Kevin Marchais

"""Check the native session and the same calls through an embedded tool registry."""

from copy import deepcopy

import numpy as np
import pytest
from meshers.agent import Session, generate_session, register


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
    assert generate_session("gyroid", 8, 0.1, 100000).call("inspect")["cells"] > 0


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
