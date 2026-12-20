# Copyright (c) 2026 Kevin Marchais

"""Inspect a Tet4 snapshot in-process or register its operations with a host."""

from __future__ import annotations

import json
from typing import TYPE_CHECKING

from . import generate
from ._meshers import AgentSession as _Native

TET4 = 4
MIN_CELLS = 4
MAX_CELLS = 64
MAX_TETS = 2_000_000

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Protocol

    from .mesh import Mesh

    class Host(Protocol):
        """Registration subset used by the adapter."""

        def add_tool(self, fn: Callable[..., dict]) -> object:
            """Register a callable using its signature and documentation."""


def bundle(mesh: Mesh, length_unit: str, *, revision: int = 0) -> dict:
    """Copy a linear volume mesh in reference coordinates.

    Returns:
        Versioned JSON-compatible input for Session. Add solver data before opening.

    Raises:
        ValueError: A mapping cannot be represented by this adapter.
    """
    if (
        mesh.tetrahedra.shape[1] != TET4
        or mesh.periodic_transforms is not None
        or mesh.parameters is not None
    ):
        msg = "Expected unmapped Tet4 with translational periodicity"
        raise ValueError(msg)
    if mesh.constraint_masks is not None and not mesh.constraint_face_tags:
        msg = "Supply explicit face tags and locked nodes for mask constraints"
        raise ValueError(msg)
    return {
        "version": 1,
        "revision": revision,
        "length_unit": length_unit,
        "points": mesh.points.tolist(),
        "cells": mesh.tetrahedra.tolist(),
        "faces": mesh.surface.tolist(),
        "tags": mesh.boundary_tags.tolist(),
        "pairs": [axis.tolist() for axis in mesh.periodic_pairs],
        "names": dict(zip(mesh.constraint_names, mesh.constraint_face_tags, strict=True)),
    }


class Session:
    """Own a native mesh snapshot. All offsets are zero-based, picks use external IDs."""

    def __init__(self, data: dict) -> None:
        """Validate and copy a versioned bundle."""
        self.native = _Native(json.dumps(data, allow_nan=False))
        self.revision: int = data["revision"]

    def call(self, operation: str, **parameters: object) -> dict:
        """Run one operation, refusing an out-of-date host revision.

        Returns:
            A bounded report or, for a host snapshot request, the full bundle.

        Raises:
            TypeError: A revision is not an integer.
        """
        revision = parameters.pop("revision", self.revision)
        if not isinstance(revision, int):
            msg = "Expected integer revision"
            raise TypeError(msg)
        request = json.dumps(dict(parameters, op=operation), allow_nan=False)
        return json.loads(self.native.call(revision, request))


def register(host: Host, session: Session) -> None:
    """Expose inspection on an existing session without transferring the full mesh."""

    def inspect(region: dict | None = None) -> dict:
        """Compare cells with face neighbors.

        Use {"picked": true} for the host selection. Omit region for all cells.
        Returns up to 16 locked node IDs in the region. Region accepts ids, node, picked, handle,
        tag, material, centroid bounds [[xmin,ymin,zmin],[xmax,ymax,zmax]] and rings.

        Returns:
            Selection, surrounding quality, constraints and solver context.
        """
        return session.call("inspect", region=region or {})

    def evaluate(metric: str | dict, region: dict | None = None, offset: int = 0) -> dict:
        """Summarize quality, dihedral, gamma, size, size_ratio, displacement or traction.

        Also accepts {"field":name}, {"neighbor_max":metric} or {"ratio":[a,b]}.
        Traction is a free-face residual, never a stress error estimate.

        Returns:
            Distribution, coverage and a page of cell IDs and values.
        """
        return session.call("evaluate", metric=metric, region=region or {}, offset=offset)

    def find(  # ruff: ignore[too-many-arguments] - Expose each bound in the MCP schema.
        metric: str | dict,
        low: float | None = None,
        high: float | None = None,
        region: dict | None = None,
        offset: int = 0,
        *,
        below: float | None = None,
    ) -> dict:
        """Find face-connected regions. Use below for a strict cutoff or high for an inclusive one.

        Low is inclusive. Omit region to scan the mesh. picked_matched counts hits in the host pick.

        Returns:
            Regions by cell count with handles valid until the next find.
        """
        return session.call(
            "find",
            metric=metric,
            region=region or {},
            range=[low, high],
            below=below,
            offset=offset,
        )

    for fn in (inspect, evaluate, find):
        host.add_tool(fn)


def generate_session(recipe: str, cells: int, tolerance: float, limit: int) -> Session:
    """Generate an implicit unit-cell mesh within explicit resolution and cell budgets.

    Returns:
        A new session independent of any open mesh.

    Raises:
        ValueError: Recipe or resource bounds are unsupported.
    """
    if (
        recipe not in {"gyroid", "schwarz_p"}
        or not MIN_CELLS <= cells <= MAX_CELLS
        or not 1 <= limit <= MAX_TETS
    ):
        msg = "Use gyroid or schwarz_p, 4..64 cells and a limit of 1..2000000 tets"
        raise ValueError(msg)
    mesh = generate(
        recipe,
        cells=cells,
        geometry_tolerance=tolerance,
        max_tetrahedra=limit,
        threads=1,
    )
    return Session(bundle(mesh, "unit cell"))
