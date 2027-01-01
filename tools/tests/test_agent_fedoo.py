# Copyright (c) 2027 Kevin Marchais

"""Check skin identity, the host bridge and the optional analytical control."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "demos" / "solver"))
import agent_fedoo as demo


@pytest.mark.parametrize("case", ["patch", "bore", "gyroid"])
def test_locked_exterior(case):
    session = demo.start(case)
    before = session.call("snapshot")
    edge = demo.longest(before)
    preview = session.call("split", edges=[edge], max_cells=128)
    after = session.call("candidate", proposal=preview["proposal"])
    for key in ("faces", "tags", "locked", "names"):
        assert after[key] == before[key]
    np.testing.assert_array_equal(after["points"][:-1], before["points"])
    assert len(after["points"]) == len(before["points"]) + 1
    if case == "gyroid":
        assert after["names"] == {"upper": 7, "lower": 8}
        assert set(after["tags"]) == set(range(1, 9))


def test_external_patch():
    pytest.importorskip("fedoo", minversion="1.3.0")
    tools = {}

    class Host:
        @staticmethod
        def add_tool(fn) -> None:
            tools[fn.__name__] = fn

    session = demo.register_exercise(Host(), "patch")
    snapshot = session.call("snapshot")
    assert "apply" not in tools
    assert tools["evaluate"]({"field": "indicator"})["covered"] == len(snapshot["cells"])
    edge = demo.longest(snapshot)
    row = next(i for i, cell in enumerate(snapshot["cells"]) if set(edge) <= set(cell))
    assert any(set(item["nodes"]) == set(edge) for item in tools["edges"](row)["edges"])
    token = tools["split"]([edge], 128)["proposal"]
    report = tools["compare"](token, rerun=True)["solver_check"]
    for state in report.values():
        assert state["passed"]
        assert state["error"] < 1e-7
    assert session.call("snapshot") == snapshot
    replay = demo.exercise("patch", "fedoo", edge, reference=True)
    assert replay["request"]["snapshot_key"] == demo.snapshot_key(snapshot)
    assert replay["after"] == report["after"]
    assert replay["tet10"]["stiffness_N_per_mm"] == pytest.approx(demo.YOUNG)
    assert replay["scores"][1]["relative_gap"]["stiffness_N_per_mm"] < 1e-8
