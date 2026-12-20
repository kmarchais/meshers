# Copyright (c) 2026 Kevin Marchais

"""A local repair must leave the equally bad patch on the right untouched."""

import numpy as np
import pytest
from meshers.agent import Session

from demos.solver.agent_defects import TARGET, exercise, verify


def propose(session, edits):
    return session.call(
        "repair",
        options={
            "region": {"picked": True},
            "objective": "gamma",
            "target": TARGET,
            "max_cells": 256,
            "max_edits": edits,
            "search_budget": 128,
        },
    )


@pytest.mark.parametrize(("case", "moves"), [("single", 1), ("batch", 9)])
def test_only_selected_defects_move(case, moves):
    data = exercise(case)
    session = Session(data)
    before = session.call("snapshot")
    hits = session.call("find", metric="gamma", range=[None, TARGET])
    assert hits["count"] == 2 * moves
    assert hits["matched"] == 16 * moves
    assert hits["picked_matched"] == 8 * moves
    if moves > 1:
        # All nine minima tie. One move cannot raise the minimum of the pick.
        with pytest.raises(ValueError, match="failed to improve"):
            propose(session, 1)
        assert session.call("snapshot") == before

    report = propose(session, moves)
    assert report["after"]["violations"] == 0
    session.call("apply", proposal=report["proposal"])
    out = session.call("snapshot")
    checked = verify(data, out)
    assert checked["moved"] == moves
    assert checked["touched"] == 24 * moves
    assert checked["gamma_min"] > 0.8
    assert session.call("find", metric="gamma", range=[None, TARGET])["matched"] == 8 * moves
    # Compute signed volumes from exported coordinates independently of the session.
    for model in (before, out):
        xyz = np.asarray(model["points"])[model["cells"]]
        volume = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) / 6
        assert np.all(volume > 0)
        assert volume.sum() == pytest.approx(1.0)

    # Even improving the remote defect would violate the request.
    right = next(p for p in out["points"] if np.isclose(p[0], 0.63))
    right[0] = 0.75
    with pytest.raises(ValueError, match="unselected"):
        verify(data, out)
    session.call("undo")
    assert session.call("snapshot") == {**before, "revision": 2}


@pytest.mark.parametrize(("case", "reason"), [("locked", "protected"), ("clean", "satisfied")])
def test_refuse_to_edit(case, reason):
    session = Session(exercise(case))
    before = session.call("snapshot")
    with pytest.raises(ValueError, match=reason):
        propose(session, 1)
    after = session.call("snapshot")
    assert verify(before, after)["unchanged"]
    with pytest.raises(ValueError, match="unchanged"):
        verify(before, {**after, "revision": 1})


def test_plate_reconnects_without_moving_nodes():
    data = exercise("plate")
    session = Session(data)
    assert len(data["selection"]) == 8
    proposal = propose(session, 1)
    assert proposal["before"]["violations"] == 2
    assert proposal["added_cells"] == proposal["removed_cells"] == 4
    session.call("apply", proposal=proposal["proposal"])
    out = session.call("snapshot")
    checked = verify(data, out)
    assert checked["moved"] == 0
    assert checked["touched"] == 4
    outside = set(range(len(data["cells"]))) - set(data["selection"])
    assert set(out["selection"]) == set(out["cell_ids"]) - outside
    assert checked["gamma_min"] >= TARGET
    assert out["faces"] == data["faces"]
    assert out["tags"] == data["tags"]
