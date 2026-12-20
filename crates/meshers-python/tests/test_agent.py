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
