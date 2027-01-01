# Copyright (c) 2026 Kevin Marchais

"""Selections keep solver row numbers and the revision on which they were made."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, ClassVar, Generic, Literal, Self, TypeVar

import numpy as np
import numpy.typing as npt

if TYPE_CHECKING:
    from .cells import Tet4Cells
    from .mesh import Mesh

Indices = npt.NDArray[np.int64]
_MAX_EXACT_INT = 2**53
_TET4_NODES = 4
_MAX_OWNERS = 2
_FACES = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])


def mesh_revision(mesh: Mesh) -> str:
    """Return a content ID covering all solver arrays and label order, excluding diagnostics."""
    digest = hashlib.sha256()
    digest.update(json.dumps([mesh.constraint_names, mesh.constraint_face_tags]).encode())
    for array in (
        mesh.points,
        mesh.tetrahedra,
        mesh.surface,
        mesh.boundary_tags,
        mesh.constraint_masks,
        mesh.parameters,
        mesh.periodic_transforms,
        *mesh.periodic_pairs,
    ):
        if array is None:
            digest.update(b"null")
        else:
            digest.update(json.dumps([array.dtype.str, array.shape]).encode())
            digest.update(np.ascontiguousarray(array).data)
    return digest.hexdigest()


def facet_ids(mesh: Mesh, boundary: Indices | None = None) -> tuple[Indices, Indices]:
    """Number unordered triangular faces so both incident cells share one ID.

    Returns:
        One row of four face IDs per cell and IDs for the optional boundary rows.

    Raises:
        ValueError: A triangle has more than two owners or a requested face has no unique owner.
    """
    facets = mesh.tetrahedra[:, _FACES].reshape(-1, 3)
    count = len(facets)
    if boundary is not None:
        facets = np.vstack((facets, boundary))
    unique, inverse = np.unique(np.sort(facets, axis=1), axis=0, return_inverse=True)
    ids = inverse.ravel()
    incidence = np.bincount(ids[:count], minlength=len(unique))
    if np.any(incidence > _MAX_OWNERS):
        msg = "Nonmanifold Tet4 face with more than two incident cells"
        raise ValueError(msg)
    if np.any(incidence[ids[count:]] != 1):
        msg = "Expected one owner per boundary face"
        raise ValueError(msg)
    return ids[:count].reshape(-1, 4), ids[count:]


@dataclass(frozen=True, slots=True, eq=False)
class Selection:
    """Tet4 entity rows, sorted by original ID. Combine with |, & or -."""

    _mesh: Mesh
    _ids: Indices | None = None
    revision: str = field(init=False)
    association: ClassVar[str]

    def __post_init__(self) -> None:
        """Capture the original mesh revision.

        Raises:
            ValueError: The mesh needs a higher-order mapping.
        """
        if self._mesh.tetrahedra.shape[1:] != (_TET4_NODES,):
            msg = "Selection requires Tet4 connectivity"
            raise ValueError(msg)
        object.__setattr__(self, "revision", self._mesh.revision)

    @property
    def _count(self) -> int:
        return {
            "cell": len(self._mesh.tetrahedra),
            "point": len(self._mesh.points),
            "face": len(self._mesh.surface),
        }[self.association]

    def __len__(self) -> int:
        """Return the number of selected entities."""
        return self._count if self._ids is None else len(self._ids)

    @property
    def mesh(self) -> Mesh:
        """Source mesh after checking its revision."""
        self.check_revision()
        return self._mesh

    def check_revision(self) -> None:
        """Reject a selection after source edits.

        Raises:
            ValueError: Coordinates, topology or labels have changed.
        """
        if self.revision != self._mesh.revision:
            msg = "Stale selection: mesh revision changed"
            raise ValueError(msg)

    @property
    def ids(self) -> Indices:
        """Sorted original row IDs, even after nested selections."""
        self.check_revision()
        return np.arange(self._count, dtype=np.int64) if self._ids is None else self._ids.copy()

    def by_ids(self, ids: npt.ArrayLike) -> Self:
        """Return rows matching original IDs, in solver order without duplicates.

        Raises:
            ValueError: IDs are not a one-dimensional array of valid integer indices.
        """
        self.check_revision()
        rows = np.asarray(ids)
        if rows.ndim != 1 or (
            rows.size
            and (rows.dtype.kind not in "iu" or rows.min() < 0 or rows.max() >= self._count)
        ):
            msg = f"Expected valid {self.association} IDs"
            raise ValueError(msg)
        selected = np.unique(rows.astype(np.int64))
        if self._ids is not None:
            selected = np.intersect1d(self._ids, selected, assume_unique=True)
        return type(self)(self._mesh, selected)

    def where(self, mask: npt.ArrayLike) -> Self:
        """Return the subset selected by a boolean array in this view's order.

        Raises:
            ValueError: The mask does not have one boolean per selected entity.
        """
        self.check_revision()
        keep = np.asarray(mask)
        if keep.dtype != np.bool_ or keep.shape != (len(self),):
            msg = f"Expected one boolean per selected {self.association}"
            raise ValueError(msg)
        ids = np.flatnonzero(keep) if self._ids is None else self._ids[keep]
        return type(self)(self._mesh, ids)

    def check_compatible(self, other: Selection) -> None:
        """Check that row numbers have the same meaning.

        Raises:
            ValueError: Entity types or revisions differ.
        """
        if self.association != other.association or self.revision != other.revision:
            msg = "Selections must have the same association and mesh revision"
            raise ValueError(msg)

    def __or__(self, other: Self) -> Self:
        """Return the union."""
        self.check_compatible(other)
        return type(self)(self._mesh, np.union1d(self.ids, other.ids))

    def __and__(self, other: Self) -> Self:
        """Return the intersection."""
        self.check_compatible(other)
        return type(self)(self._mesh, np.intersect1d(self.ids, other.ids, assume_unique=True))

    def __sub__(self, other: Self) -> Self:
        """Return the difference."""
        self.check_compatible(other)
        return type(self)(self._mesh, np.setdiff1d(self.ids, other.ids, assume_unique=True))

    def _boundary(self, mask: npt.NDArray[np.bool_]) -> Self:
        faces = self._mesh.faces.where(mask)
        if self.association == "face":
            return self.by_ids(faces.ids)
        if self.association == "point":
            return self.by_ids(faces.node_ids)
        return self.by_ids(faces.owners)

    def named(self, name: str) -> Self:
        """Return faces on a named surface, their nodes or their owning cells."""
        return self._boundary(self.mesh.constraint_face_mask(name))

    def tagged(self, tag: int) -> Self:
        """Return rows incident on boundary triangles with the given tag."""
        return self._boundary(self._mesh.boundary_tags == tag)

    def field(self, values: npt.ArrayLike, *, name: str, unit: str) -> EntityField[Self]:
        """Bind one finite scalar or vector per selected row, in solver order.

        Returns:
            A snapshot of the solver values with the selection's revision and association.

        Raises:
            ValueError: Invalid shape, values, field name or unit.
        """
        self.check_revision()
        data = np.asarray(values)
        valid_shape = data.ndim in {1, 2} and len(data) == len(self) and data.shape[1:] != (0,)
        labels = (name, unit)
        if (
            not valid_shape
            or data.dtype.kind not in "iuf"
            or not np.isfinite(data).all()
            or not all(isinstance(s, str) and s.strip() for s in labels)
        ):
            msg = "Expected a name, unit and one finite scalar or vector per selected row"
            raise ValueError(msg)
        if data.dtype.kind in "iu" and (
            np.any(data > _MAX_EXACT_INT) or np.any(data < -_MAX_EXACT_INT)
        ):
            msg = "Integer field exceeds the exact float64 range"
            raise ValueError(msg)
        array = np.asarray(data, dtype=np.float64)
        values_copy = np.frombuffer(array.tobytes(), dtype=np.float64).reshape(array.shape)
        return EntityField(self, values_copy, name, unit)


class Nodes(Selection):
    """Point rows in the original node numbering."""

    __slots__ = ()
    association = "point"

    @property
    def coordinates(self) -> npt.NDArray[np.float64]:
        """Physical coordinates in selection order."""
        return self._mesh.points[self.ids]

    @property
    def cells(self) -> Tet4Cells:
        """All cells touching at least one selected node."""
        return self._mesh.cells.where(np.isin(self._mesh.tetrahedra, self.ids).any(axis=1))


class Faces(Selection):
    """Boundary triangles in exported order."""

    __slots__ = ()
    association = "face"

    @property
    def connectivity(self) -> Indices:
        """Selected triangles with original winding and point IDs."""
        return self._mesh.surface[self.ids]

    @property
    def node_ids(self) -> Indices:
        """Unique mesh point IDs on the selected faces."""
        return np.unique(self.connectivity)

    @property
    def nodes(self) -> Nodes:
        """Incident mesh points."""
        return self._mesh.nodes.by_ids(self.node_ids)

    @property
    def owners(self) -> Indices:
        """One original owning cell ID per selected boundary triangle."""
        facets, selected = facet_ids(self._mesh, self.connectivity)
        owner = np.empty(facets.size, dtype=np.int64)
        owner[facets] = np.arange(len(facets))[:, None]
        return owner[selected]

    @property
    def cells(self) -> Tet4Cells:
        """All tetrahedra owning a selected face."""
        return self._mesh.cells.by_ids(self.owners)


_Rows = TypeVar("_Rows", bound=Selection)


@dataclass(frozen=True, slots=True, eq=False)
class EntityField(Generic[_Rows]):
    """Solver data associated with a selection. Create with `selection.field`."""

    selection: _Rows
    values: npt.NDArray[np.float64]
    name: str
    unit: str

    @property
    def association(self) -> str:
        """Entity kind of each row."""
        return self.selection.association

    @property
    def revision(self) -> str:
        """Mesh content ID at binding time."""
        return self.selection.revision

    def where(self, mask: npt.ArrayLike) -> _Rows:
        """Return the entities selected by a mask in field order."""
        return self.selection.where(mask)

    def on(self, rows: Selection) -> npt.NDArray[np.float64]:
        """Return a subset in the requested selection's order.

        Raises:
            ValueError: An entity is missing or the revision or association differs.
        """
        self.selection.check_compatible(rows)
        source, target = self.selection.ids, rows.ids
        indices = np.searchsorted(source, target)
        if np.any(indices >= len(source)) or not np.array_equal(source[indices], target):
            msg = "Field is missing requested rows"
            raise ValueError(msg)
        return self.values[indices]

    def to_cells(self, reduction: Literal["min", "max", "mean"]) -> EntityField[Tet4Cells]:
        """Return a componentwise reduction over selected nodes or faces touching each cell.

        Only cells with a contribution are returned. The mean is unweighted.

        Raises:
            ValueError: Unknown reduction.
            TypeError: Field already associated with cells.
        """
        rows = self.selection
        mesh = rows.mesh
        if isinstance(rows, Nodes):
            cell_ids, local = np.nonzero(np.isin(mesh.tetrahedra, rows.ids))
            values = self.values[np.searchsorted(rows.ids, mesh.tetrahedra[cell_ids, local])]
        elif isinstance(rows, Faces):
            cell_ids, values = rows.owners, self.values
        else:
            msg = "Reduction requires a point or face field"
            raise TypeError(msg)
        ids, inverse, counts = np.unique(cell_ids, return_inverse=True, return_counts=True)
        shape = (len(ids), *values.shape[1:])
        if reduction == "mean":
            result = np.zeros(shape)
            np.add.at(result, inverse, values)
            result /= counts if values.ndim == 1 else counts[:, None]
        elif reduction in {"min", "max"}:
            result = np.full(shape, np.inf if reduction == "min" else -np.inf)
            combine = np.minimum if reduction == "min" else np.maximum
            combine.at(result, inverse, values)
        else:
            msg = "Reduction must be min, max or mean"
            raise ValueError(msg)
        return mesh.cells.by_ids(ids).field(result, name=self.name, unit=self.unit)
