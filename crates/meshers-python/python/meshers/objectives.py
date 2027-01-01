# Copyright (c) 2027 Kevin Marchais

"""Check host estimates against physical and resource limits for one Tet4 preview."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal

import numpy as np

from .agent import Session

if TYPE_CHECKING:
    from collections.abc import Callable


def snapshot_key(snapshot: dict) -> str:
    """Identify a specific solve input, including its labels and revision.

    Returns:
        Digest of the canonical JSON input. Sibling previews share a revision.
    """
    data = json.dumps(snapshot, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(data.encode()).hexdigest()


@dataclass(frozen=True)
class SolverObjective:
    """Host policy for accepting a candidate. Lengths use the bundle length unit."""

    unit: str
    limit: float
    max_cells: int
    max_free_dofs: int
    metric: Literal["maximum", "volume_rms"] = "maximum"
    edge_limit: float | None = None
    min_volume_fraction: float = 1.0
    bounds: tuple[tuple[float, float, float], tuple[float, float, float]] | None = None

    def __post_init__(self) -> None:
        """Reject ambiguous policies before registration.

        Raises:
            ValueError: A limit, unit or metric is invalid.
        """
        if not self.unit.strip() or self.metric not in {"maximum", "volume_rms"}:
            msg = "Specify the error unit and either maximum or volume_rms"
            raise ValueError(msg)
        if not math.isfinite(self.limit) or self.limit < 0:
            msg = "Expected a finite nonnegative error limit"
            raise ValueError(msg)
        for budget in (self.max_cells, self.max_free_dofs):
            if type(budget) is not int or budget <= 0:
                msg = "Expected positive integer budgets"
                raise ValueError(msg)
        if self.edge_limit is None:
            if self.bounds is not None or self.min_volume_fraction != 1:
                msg = "Regional coverage needs an edge_limit"
                raise ValueError(msg)
        elif (
            not math.isfinite(self.edge_limit)
            or self.edge_limit <= 0
            or not 0 <= self.min_volume_fraction <= 1
        ):
            msg = "Expected a positive length and a volume fraction in [0, 1]"
            raise ValueError(msg)

    def evaluate(self, snapshot: dict, solve: Callable[[dict], dict]) -> dict:
        """Measure a fresh solve. Error rows must follow snapshot cell order.

        Returns:
            Error, worst cell ID, budgets, optional regional coverage and decision.
            Skip the solve if the mesh already exceeds the cell budget.

        Raises:
            ValueError: Invalid cell volumes or a nonfinite error.
        """
        count = len(snapshot["cells"])
        if count > self.max_cells:
            return {"cells": count, "passed": False, "failed": ["max_cells"]}
        key = snapshot_key(snapshot)
        result = solve(snapshot)
        dofs, values = self._validated(snapshot, key, result)
        worst = int(np.argmax(values))
        error = float(values[worst])
        if self.metric == "volume_rms" and error:
            xyz = np.asarray(snapshot["points"])[snapshot["cells"]]
            weights = np.linalg.det(xyz[:, 1:] - xyz[:, :1])
            if not np.all(np.isfinite(weights) & (weights > 0)):
                msg = "Expected positive finite cell volumes"
                raise ValueError(msg)
            weights /= weights.max()
            error *= math.sqrt(float(np.average((values / error) ** 2, weights=weights)))
        if not math.isfinite(error):
            msg = "Expected a finite aggregate error"
            raise ValueError(msg)
        failed = []
        if error > self.limit:
            failed.append("error")
        if dofs > self.max_free_dofs:
            failed.append("max_free_dofs")
        coverage = None
        if self.edge_limit is not None:
            coverage = self._coverage(snapshot)
            if not coverage["passed"]:
                failed.append("resolution")
        return {
            "snapshot_key": key,
            "cells": count,
            "free_dofs": dofs,
            "error": error,
            "unit": self.unit,
            "metric": self.metric,
            "worst_cell": snapshot["cell_ids"][worst],
            "resolution": coverage,
            "failed": failed,
            "passed": not failed,
        }

    def _validated(self, snapshot: dict, key: str, result: dict) -> tuple[int, np.ndarray]:
        count = len(snapshot["cells"])
        if result.get("snapshot_key") != key or snapshot_key(snapshot) != key:
            msg = "Solver result does not match the requested snapshot"
            raise ValueError(msg)
        if result.get("unit") != self.unit or result.get("converged") is not True:
            msg = "Expected a converged solve in the requested unit"
            raise ValueError(msg)
        dofs = result.get("free_dofs")
        if type(dofs) is not int or dofs < 0:
            msg = "Expected a nonnegative integer free_dofs count"
            raise ValueError(msg)
        errors = result.get("errors")
        values = np.asarray(errors)
        if (
            np.ma.is_masked(errors)
            or values.shape != (count,)
            or values.dtype.kind not in "iuf"
            or not np.isfinite(values).all()
            or np.any(values < 0)
        ):
            msg = "Expected a finite nonnegative error for every cell"
            raise ValueError(msg)
        return dofs, values.astype(np.float64, copy=False)

    def _coverage(self, snapshot: dict) -> dict:
        return Session(snapshot).call(
            "resolution",
            edge_limit=self.edge_limit,
            min_volume_fraction=self.min_volume_fraction,
            region={"bounds": self.bounds} if self.bounds is not None else {},
        )

    def replay(self, snapshot: dict, request: dict, solve: Callable[[dict], dict]) -> dict:
        """Rebuild a split or repair in isolation and check both solves.

        Returns:
            The proposal and checks, without changing a live session.

        Raises:
            ValueError: The request is stale or is not a preview operation.
        """
        if request.get("operation") not in {"repair", "split"} or request.get(
            "snapshot_key",
        ) != snapshot_key(snapshot):
            msg = "Expected a split or repair request for this snapshot"
            raise ValueError(msg)
        session = Session(snapshot)
        proposal = session.call(request["operation"], **request["parameters"])
        after = session.call("candidate", proposal=proposal["proposal"])
        return {
            "proposal": proposal,
            "before": self.evaluate(session.call("snapshot"), solve),
            "after": self.evaluate(after, solve),
        }
