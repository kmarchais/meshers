# Copyright (c) 2026 Kevin Marchais

"""Inspect a Tet4 snapshot in-process or register its operations with a host."""

from __future__ import annotations

import json
from typing import TYPE_CHECKING

from . import generate, remesh_patches
from ._meshers import AgentSession as _Native
from .laguerre import Partition

TET4 = 4
MIN_CELLS = 4
MAX_CELLS = 64
MAX_TETS = 2_000_000

if TYPE_CHECKING:
    from collections.abc import Callable
    from typing import Protocol

    from .mesh import Mesh
    from .objectives import SolverObjective

    class Host(Protocol):
        """Registration subset used by the adapter."""

        def add_tool(self, fn: Callable[..., dict]) -> object:
            """Register a callable using its signature and documentation."""


def bundle(mesh: Mesh | Partition, length_unit: str, *, revision: int = 0) -> dict:
    """Copy a linear volume mesh in reference coordinates.

    Returns:
        Versioned JSON-compatible input for Session. Add solver data before opening.

    Raises:
        ValueError: A mapping cannot be represented by this adapter.
    """
    if isinstance(mesh, Partition):
        labels = {"materials": mesh.regions.tolist()}
    elif (
        mesh.tetrahedra.shape[1] != TET4
        or mesh.periodic_transforms is not None
        or mesh.parameters is not None
    ):
        msg = "Expected unmapped Tet4 with translational periodicity"
        raise ValueError(msg)
    elif mesh.constraint_masks is not None and not mesh.constraint_face_tags:
        msg = "Supply explicit face tags and locked nodes for mask constraints"
        raise ValueError(msg)
    else:
        labels = {"names": dict(zip(mesh.constraint_names, mesh.constraint_face_tags, strict=True))}
    return {
        "version": 1,
        "revision": revision,
        "length_unit": length_unit,
        "points": mesh.points.tolist(),
        "cells": mesh.tetrahedra.tolist(),
        "faces": mesh.surface.tolist(),
        "tags": mesh.boundary_tags.tolist(),
        "pairs": [axis.tolist() for axis in mesh.periodic_pairs],
        **labels,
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
        response = json.loads(self.native.call(revision, request))
        if operation in {"apply", "undo"}:
            self.revision = response["revision"]
        return response


def register(
    host: Host,
    session: Session,
    *,
    edits: bool = False,
    solve: Callable[[dict], dict] | None = None,
    objective: SolverObjective | None = None,
) -> None:
    """Register previews and optionally gate commits on a fresh host solve.

    Raises:
        ValueError: A solver objective requires a solver callback.
    """
    if objective is not None and solve is None:
        msg = "Configure solve with a solver objective"
        raise ValueError(msg)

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

    def resolution(
        edge_limit: float,
        min_volume_fraction: float,
        region: dict | None = None,
    ) -> dict:
        """Check the volume fraction whose longest edge meets a physical length limit.

        Returns:
            Coverage inside the region and outside it. Empty regions never pass.
        """
        return session.call(
            "resolution",
            region=region or {},
            edge_limit=edge_limit,
            min_volume_fraction=min_volume_fraction,
        )

    for fn in (inspect, evaluate, find, resolution):
        host.add_tool(fn)

    def split(edges: list[list[int]], max_cells: int, *, coupled: bool = False) -> dict:
        """Preview bisection of disjoint edge stars using endpoint solver IDs.

        Explicitly enable coupled edits to include periodic images. The budget
        counts all replacement cells. Other edges retain their original nodes.

        Returns:
            Change in signed volume and shape, number of CAD projections and periodic pairs.
        """
        return session.call("split", edges=edges, max_cells=max_cells, coupled=coupled)

    host.add_tool(split)
    _register_repair(host, session, edits=edits, solve=solve, policy=objective)


def _register_repair(
    host: Host,
    session: Session,
    *,
    edits: bool,
    solve: Callable[[dict], dict] | None,
    policy: SolverObjective | None,
) -> None:
    """Keep proposals available to read-only hosts, leaving commits to the owner."""

    def repair(  # ruff: ignore[too-many-arguments] - Keep the objective and each budget explicit in the tool schema.
        region: dict,
        objective: str,
        target: float,
        max_cells: int,
        *,
        max_edits: int = 1,
        search_budget: int = 500,
        size_field: str | None = None,
    ) -> dict:
        """Preview a fixed-shell edit on a selected patch.

        Use gamma or dihedral (degrees) for minimum shape, size for maximum
        cube root of volume. Use {"picked": true} to stay within the host pick.
        Add rings only with permission. For tied defects, allow multiple edits
        in one preview. To keep counts fixed, check added_nodes is zero and
        added_cells equals removed_cells before applying.

        Returns:
            Proposal number, actual search method, patch scores and remaining violations.
        """
        return session.call(
            "repair",
            options={
                "region": region,
                "objective": objective,
                "target": target,
                "max_cells": max_cells,
                "max_edits": max_edits,
                "search_budget": search_budget,
                "size_field": size_field,
            },
        )

    def compare(proposal: int, *, rerun: bool = False) -> dict:
        """Check candidate results against the base patch.

        Returns:
            Scores and remaining violations. If requested, also return fresh results
            from the same host solver on the original and candidate snapshots.

        Raises:
            ValueError: The host has no solver configured.
        """
        report = session.call("compare", proposal=proposal)
        if rerun:
            if solve is None:
                msg = "The host has no solver configured"
                raise ValueError(msg)
            before = session.call("snapshot", revision=report["revision"])
            after = session.call("candidate", proposal=proposal, revision=report["revision"])
            if policy is None:
                report["solver_check"] = {"before": solve(before), "after": solve(after)}
            else:
                report["solver_check"] = {
                    "before": policy.evaluate(before, solve),
                    "after": policy.evaluate(after, solve),
                }
        return report

    host.add_tool(repair)
    host.add_tool(compare)
    if edits:
        _register_edits(host, session, solve, policy)


def _register_edits(
    host: Host,
    session: Session,
    solve: Callable[[dict], dict] | None,
    policy: SolverObjective | None,
) -> None:
    def apply(proposal: int, revision: int, *, accept_partial: bool = False) -> dict:
        """Accept a preview, invalidating solver data and find handles.

        When selection_preserved is true, recheck with {"picked": true}.
        Replacement cells have new IDs.

        Returns:
            New revision of the session.

        Raises:
            ValueError: The candidate failed the host solver policy.
        """
        if policy is not None and solve is not None:
            candidate = session.call("candidate", proposal=proposal, revision=revision)
            check = policy.evaluate(candidate, solve)
            if not check["passed"]:
                msg = f"Rejected by solver objective: {', '.join(check['failed'])}"
                raise ValueError(msg)
        return session.call(
            "apply",
            proposal=proposal,
            revision=revision,
            accept_partial=accept_partial,
        )

    def undo(revision: int) -> dict:
        """Restore the previous snapshot once.

        Returns:
            New revision of the restored model.
        """
        return session.call("undo", revision=revision)

    host.add_tool(apply)
    host.add_tool(undo)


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


def register_generation(host: Host, preview: Callable[[Session], None]) -> None:
    """Offer bounded generation and let the host retain an independent session."""

    def generate(recipe: str, cells: int, tolerance: float, limit: int) -> dict:
        """Preview a new gyroid or schwarz_p unit cell, keeping the open mesh intact.

        Returns:
            Reproducible recipe and quality report.
        """
        candidate = generate_session(recipe, cells, tolerance, limit)
        report = candidate.call("inspect")
        preview(candidate)
        return {
            "recipe": {"recipe": recipe, "cells": cells, "tolerance": tolerance, "limit": limit},
            "report": report,
        }

    host.add_tool(generate)


def register_surface(host: Host, surface: dict, preview: Callable[[dict], None]) -> None:
    """Offer whole-surface remeshing separately from volume repair."""

    def remesh_surface(length: float, iterations: int = 3) -> dict:
        """Preview a new tagged triangle surface. This affects the entire skin.

        Returns:
            Mesh counts and shape diagnostics. The host retains both surfaces.
        """
        candidate = remesh_patches(
            surface["points"],
            surface["triangles"],
            surface["patches"],
            length,
            iterations=iterations,
        )
        preview(dict(candidate))
        return {
            "points": len(candidate["points"]),
            "triangles": len(candidate["triangles"]),
            "diagnostics": candidate["diagnostics"],
        }

    host.add_tool(remesh_surface)
