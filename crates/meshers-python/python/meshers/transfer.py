# Copyright (c) 2027 Kevin Marchais

"""Transfer solver fields between nonperiodic linear tetrahedral meshes."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal, Self

import numpy as np

if TYPE_CHECKING:
    from collections.abc import Iterator

    import numpy.typing as npt

    from .mesh import Mesh
    from .selection import EntityField

_PAIR_LIMIT = 16384


class UnmappedPointsError(ValueError):
    """Target point IDs for which no source tetrahedron contains the point."""

    def __init__(self, ids: np.ndarray) -> None:
        """Retain all missing rows while bounding the message size."""
        self.ids = ids.copy()
        super().__init__(f"{len(ids)} unmapped points, first IDs {ids[:10].tolist()}")


def _volumes(mesh: Mesh) -> np.ndarray:
    if any(len(pairs) for pairs in mesh.periodic_pairs):
        msg = "Transfer requires nonperiodic meshes"
        raise ValueError(msg)
    cells = mesh.cells
    if (
        not len(cells)
        or mesh.tetrahedra.dtype.kind not in "iu"
        or np.any(mesh.tetrahedra < 0)
        or np.any(mesh.tetrahedra >= len(mesh.points))
        or not np.isfinite(mesh.points).all()
    ):
        msg = "Invalid Tet4 connectivity or coordinates"
        raise ValueError(msg)
    volumes = cells.signed_volumes
    if not np.all(np.isfinite(volumes) & (volumes > 0)):
        msg = "Transfer requires finite, positive Tet4 volumes"
        raise ValueError(msg)
    return volumes


def _pairs(
    points: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    # Split the queries along their longest axis. Discard boxes that miss
    # each half before forming any point-by-cell array.
    pending = [(np.arange(len(points)), np.arange(len(lo)))]
    while pending:
        rows, cells = pending.pop()
        xyz = points[rows]
        keep = (hi[cells] >= xyz.min(axis=0)) & (lo[cells] <= xyz.max(axis=0))
        cells = cells[keep.all(axis=1)]
        if not len(cells):
            continue
        if len(rows) * len(cells) > _PAIR_LIMIT and len(rows) > 1:
            axis = np.argmax(np.ptp(xyz, axis=0))
            mid = len(rows) // 2
            order = rows[np.argpartition(xyz[:, axis], mid)]
            pending.extend(((order[mid:], cells), (order[:mid], cells)))
            continue
        hit = (xyz[:, None] >= lo[cells]) & (xyz[:, None] <= hi[cells])
        i, j = np.nonzero(hit.all(axis=2))
        yield rows[i], cells[j]


def _basis(vertices: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    edges = vertices[:, 1:] - vertices[:, :1]
    inverse = np.linalg.inv(edges)
    # Ill-conditioned cells amplify roundoff. Bound the slack even for near-singular cells.
    condition = np.linalg.norm(edges, axis=(1, 2)) * np.linalg.norm(inverse, axis=(1, 2))
    eps = np.finfo(float).eps
    return inverse, np.minimum(64 * eps * condition, np.sqrt(eps))


def _interpolate(source: Mesh, values: np.ndarray, mesh: Mesh) -> np.ndarray:
    xyz = source.points[source.tetrahedra]
    origin = xyz[:, 0]
    inverse, tolerance = _basis(xyz)
    # Allow roundoff at shared faces. Never substitute a nearest node.
    pad = 64 * np.finfo(float).eps * np.max(np.abs(xyz), axis=1)
    lo, hi = xyz.min(axis=1) - pad, xyz.max(axis=1) + pad
    mapped = np.empty((len(mesh.points), *values.shape[1:]))
    found = np.zeros(len(mesh.points), dtype=bool)
    for rows, cells in _pairs(mesh.points, lo, hi):
        local = np.einsum("ni,nij->nj", mesh.points[rows] - origin[cells], inverse[cells])
        weights = np.column_stack((1 - local.sum(axis=1), local))
        inside = (weights >= -tolerance[cells, None]).all(axis=1)
        # A continuous field has one trace. Break face ties by lowest cell ID.
        ids, first = np.unique(rows[inside], return_index=True)
        vertices = source.tetrahedra[cells[inside][first]]
        mapped[ids] = np.einsum("ni,ni...->n...", weights[inside][first], values[vertices])
        found[ids] = True
    if not found.all():
        raise UnmappedPointsError(np.flatnonzero(~found))
    return mapped


@dataclass(frozen=True, slots=True, eq=False)
class CellOverlaps:
    """Sparse physical intersection volumes between two Tet4 grids.

    Use `create` with source cell IDs, target cell IDs and positive volumes
    in cubed mesh units. The caller computes the geometric intersections.
    Coverage checks verify the two sets of cell volumes, not the locations
    of the overlaps.
    """

    source_revision: str
    target_revision: str
    source_ids: np.ndarray
    target_ids: np.ndarray
    volumes: np.ndarray

    @classmethod
    def create(
        cls,
        source: Mesh,
        target: Mesh,
        source_ids: npt.ArrayLike,
        target_ids: npt.ArrayLike,
        volumes: npt.ArrayLike,
    ) -> Self:
        """Return a checked overlap map bound to both mesh revisions."""
        arrays = [np.asarray(a) for a in (source_ids, target_ids, volumes)]
        record = cls(
            source.revision,
            target.revision,
            *(np.frombuffer(a.tobytes(), dtype=a.dtype).reshape(a.shape) for a in arrays),
        )
        record.check(_volumes(source), _volumes(target))
        return record

    def check(self, source: np.ndarray, target: np.ndarray) -> None:
        """Check IDs and both marginal volumes.

        Raises:
            ValueError: Invalid intersections or missing or excess coverage.
        """
        vol = self.volumes
        if vol.ndim != 1 or vol.dtype.kind not in "iuf" or not np.all(np.isfinite(vol) & (vol > 0)):
            msg = "Expected finite positive overlap volumes"
            raise ValueError(msg)
        for ids, expected in ((self.source_ids, source), (self.target_ids, target)):
            if (
                ids.shape != vol.shape
                or ids.dtype.kind not in "iu"
                or np.any(ids < 0)
                or np.any(ids >= len(expected))
            ):
                msg = "Expected one valid source and target cell ID per overlap"
                raise ValueError(msg)
            rows = ids.astype(np.int64)
            total = np.bincount(rows, vol, minlength=len(expected))
            count = np.bincount(rows, minlength=len(expected))
            if np.any(abs(total - expected) > _roundoff(count) * expected):
                msg = "Incomplete or excessive cell overlap coverage"
                raise ValueError(msg)


def _roundoff(count: np.ndarray) -> np.ndarray:
    # Each determinant, weighted product and accumulation rounds in float64.
    return (64 + count) * np.finfo(float).eps


def _materials(mesh: Mesh, field: EntityField) -> np.ndarray:
    labels = field.on(mesh.cells)
    if labels.ndim != 1 or np.any(labels != np.trunc(labels)):
        msg = "Expected one integer material ID per cell"
        raise ValueError(msg)
    return labels


def _totals(
    values: np.ndarray,
    volume: np.ndarray,
    groups: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    weighted = volume[:, None] * values.reshape(len(volume), -1)
    totals = np.zeros((int(groups.max()) + 1, weighted.shape[1]))
    scale = np.zeros_like(totals)
    np.add.at(totals, groups, weighted)
    np.add.at(scale, groups, np.abs(weighted))
    return totals, scale


def _material_groups(
    source: Mesh,
    mesh: Mesh,
    materials: tuple[EntityField, EntityField] | None,
) -> tuple[np.ndarray, np.ndarray]:
    if materials is None:
        return np.zeros(len(source.cells), dtype=int), np.zeros(len(mesh.cells), dtype=int)
    ids = np.concatenate((_materials(source, materials[0]), _materials(mesh, materials[1])))
    groups = np.unique(ids, return_inverse=True)[1].ravel()
    return groups[: len(source.cells)], groups[len(source.cells) :]


def _project(
    field: EntityField,
    mesh: Mesh,
    overlaps: CellOverlaps,
    materials: tuple[EntityField, EntityField] | None,
) -> np.ndarray:
    source = field.selection.mesh
    if (source.revision, mesh.revision) != (overlaps.source_revision, overlaps.target_revision):
        msg = "Overlap map revision mismatch"
        raise ValueError(msg)
    old, new = _volumes(source), _volumes(mesh)
    overlaps.check(old, new)
    values = field.on(source.cells)
    src, dst = overlaps.source_ids, overlaps.target_ids
    old_groups, new_groups = _material_groups(source, mesh, materials)
    if np.any(old_groups[src] != new_groups[dst]):
        msg = "Overlap crosses a material interface"
        raise ValueError(msg)
    result = np.zeros((len(new), *values.shape[1:]))
    np.add.at(result, dst, np.einsum("i,i...->i...", overlaps.volumes / new[dst], values[src]))
    before, scale = _totals(values, old, old_groups)
    after, _ = _totals(result, new, new_groups)
    bound = (
        _roundoff(
            np.bincount(old_groups[src]) + np.bincount(old_groups) + np.bincount(new_groups),
        )[:, None]
        * scale
    )
    if not np.all(np.isfinite(before) & np.isfinite(after) & (abs(before - after) <= bound)):
        msg = "Cell integral changed within a material"
        raise ValueError(msg)
    return result


def _nested(source: Mesh, target: Mesh, parents: npt.ArrayLike) -> CellOverlaps:
    # Coverage alone cannot detect swapped parents of equal volume.
    mapping = CellOverlaps.create(
        source,
        target,
        parents,
        target.cells.ids,
        target.cells.signed_volumes,
    )
    old = source.points[source.tetrahedra]
    inverse, tolerance = _basis(old)
    ids = mapping.source_ids
    child = target.points[target.tetrahedra]
    local = (child - old[ids, :1]) @ inverse[ids]
    tol = tolerance[ids, None]
    if (
        not np.isfinite(local).all()
        or np.any(local < -tol[..., None])
        or np.any(local.sum(axis=2) > 1 + tol)
    ):
        msg = "Child tetrahedron lies outside its supplied parent"
        raise ValueError(msg)
    return mapping


def transfer(  # ruff: ignore[too-many-arguments] - Keep parent rows and physical overlaps explicit.
    field: EntityField,
    target: Mesh,
    *,
    method: Literal["linear", "parent", "conservative"],
    parents: npt.ArrayLike | None = None,
    overlaps: CellOverlaps | None = None,
    materials: tuple[EntityField, EntityField] | None = None,
) -> EntityField:
    """Map a complete point or cell field without changing its name or units.

    Use `linear` for continuous nodal fields, `parent` to copy cell labels
    after nested splits, and `conservative` for piecewise constant cell
    averages. Supply parent row IDs or physical intersection volumes.
    Pass `materials=(old_ids, new_ids)` to check per-material conservation.
    For missing points, `UnmappedPointsError.ids` lists all affected target rows.

    Returns:
        A new field in the target mesh's solver order.

    Raises:
        ValueError: Stale or incomplete data, or incompatible transfer inputs.
    """
    source = field.selection.mesh
    if method == "linear":
        if any(v is not None for v in (parents, overlaps, materials)):
            msg = "Linear interpolation takes no cell mapping"
            raise ValueError(msg)
        _volumes(source)
        _volumes(target)
        values = _interpolate(source, field.on(source.nodes), target)
        return target.nodes.field(values, name=field.name, unit=field.unit)
    if parents is not None:
        if overlaps is not None:
            msg = "Supply either parents or overlaps"
            raise ValueError(msg)
        overlaps = _nested(source, target, parents)
    if method == "parent" and parents is not None and overlaps is not None and materials is None:
        values = field.on(source.cells)[overlaps.source_ids]
    elif method == "conservative" and overlaps is not None:
        values = _project(field, target, overlaps, materials)
    else:
        msg = "Use parent with parent rows only or conservative with parents or overlaps"
        raise ValueError(msg)
    return target.cells.field(values, name=field.name, unit=field.unit)
