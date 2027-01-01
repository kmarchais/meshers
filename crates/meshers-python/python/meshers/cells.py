# Copyright (c) 2026 Kevin Marchais

"""Cell inspection in the original Tet4 row order."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np
import numpy.typing as npt

from . import _meshers
from .selection import EntityField, Indices, Nodes, Selection, facet_ids

Points = npt.NDArray[np.float64]


def longest_edges(vertices: Points) -> Points:
    """Return the maximum of the six physical edge lengths for each Tet4."""
    longest = np.zeros(len(vertices))
    for i, j in combinations(range(4), 2):
        np.maximum(longest, np.linalg.norm(vertices[:, i] - vertices[:, j], axis=1), out=longest)
    return longest


def signed_quality(vertices: Points) -> Points:
    """Return signed MMG quality for each linear tetrahedron."""
    determinant = np.linalg.det(vertices[:, 1:] - vertices[:, :1])
    edges = sum(
        np.sum((vertices[:, a] - vertices[:, b]) ** 2, axis=1)
        for a in range(4)
        for b in range(a + 1, 4)
    )
    return np.sign(determinant) * np.sqrt(432 * determinant**2 / edges**3)


class Tet4Cells(Selection):
    """A view of all or selected linear tetrahedra. Start with `mesh.cells`."""

    __slots__ = ()
    association = "cell"

    @property
    def nodes(self) -> Nodes:
        """Points incident on the selected cells."""
        return self.mesh.nodes.by_ids(self.node_ids)

    @property
    def connectivity(self) -> Indices:
        """Selected tetrahedra in the original point numbering."""
        if self._ids is not None:
            self.check_revision()
        cells = self._mesh.tetrahedra
        return cells if self._ids is None else cells[self._ids]

    @property
    def node_ids(self) -> Indices:
        """Sorted unique point indices incident on the selected cells."""
        return np.unique(self.connectivity)

    @property
    def centers(self) -> Points:
        """Physical centroids, one row per selected cell."""
        return self._mesh.points[self.connectivity].mean(axis=1)

    @property
    def signed_volumes(self) -> Points:
        """Signed volumes in cubed coordinate units. Inverted cells are negative."""
        vertices = self._mesh.points[self.connectivity]
        return np.linalg.det(vertices[:, 1:] - vertices[:, :1]) / 6

    @property
    def mmg_quality(self) -> Points:
        """Signed MMG quality. A regular, positively oriented tetrahedron scores one."""
        return signed_quality(self._mesh.points[self.connectivity])

    @property
    def interior_edges(self) -> Indices:
        """Unique non-surface edges touching these cells, sorted by original point IDs."""
        mesh = self.mesh
        edges = self.connectivity[:, list(combinations(range(4), 2))].reshape(-1, 2)
        skin = mesh.surface[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
        pairs = np.sort(np.vstack((edges, skin)), axis=1)
        unique, inverse = np.unique(pairs, axis=0, return_inverse=True)
        ids = inverse.ravel()
        return unique[np.setdiff1d(ids[: len(edges)], ids[len(edges) :])]

    def expand(self, layers: int = 1) -> Tet4Cells:
        """Return this selection plus neighbors across shared triangular faces.

        Only shared point IDs establish adjacency. Periodic images remain separate.

        Raises:
            ValueError: Invalid layer count or nonmanifold face.
        """
        self.check_revision()
        if isinstance(layers, bool) or not isinstance(layers, (int, np.integer)) or layers < 0:
            msg = "layers must be a nonnegative integer"
            raise ValueError(msg)
        if not layers or not len(self) or self._ids is None:
            return self
        facets, _ = facet_ids(self._mesh)
        marked = np.zeros(len(facets), dtype=bool)
        marked[self._ids] = True
        touched = np.zeros(facets.size, dtype=bool)
        for _layer in range(layers):
            touched[facets[marked]] = True
            expanded = touched[facets].any(axis=1)
            if np.array_equal(marked, expanded):
                break
            marked = expanded
        return Tet4Cells(self._mesh, np.flatnonzero(marked))

    def size_field(
        self,
        lengths: npt.ArrayLike | EntityField[Tet4Cells],
        *,
        outside: float,
    ) -> CellTargets:
        """Return a spatial size field from one length or one per selected cell.

        Pass the result as `size_field` to `adapt_intersection`. It returns the smallest
        target among selected cells containing each query point, including their faces,
        edges and vertices. All other points receive `outside`. Both lengths and
        coordinates use physical units. A bound cell field supplies values by original
        ID and preserves its unit. The field owns a copy of the selected geometry.

        Raises:
            ValueError: Empty selection, invalid cell geometry, mismatched array length
                or a target that is nonfinite or nonpositive.
        """
        self.check_revision()
        name = unit = None
        if isinstance(lengths, EntityField):
            name, unit = lengths.name, lengths.unit
            lengths = lengths.on(self)
        sizes = np.asarray(lengths)
        if sizes.dtype.kind not in "iuf":
            msg = "Cell lengths must be real numbers"
            raise ValueError(msg)
        if sizes.ndim == 0:
            sizes = np.broadcast_to(sizes, (len(self),))
        if sizes.shape != (len(self),):
            msg = "Expected one length per selected Tet4 cell"
            raise ValueError(msg)
        values = np.frombuffer(np.asarray(sizes, dtype=np.float64).tobytes(), dtype=np.float64)
        native = _meshers.CellSizeField(self._mesh.points, self.connectivity, values, outside)
        ids = np.frombuffer(self.ids.tobytes(), dtype=np.int64)
        return CellTargets(self.revision, ids, values, float(outside), name, unit, native)


@dataclass(frozen=True, slots=True, eq=False)
class CellTargets:
    """Spatial snapshot created by `Tet4Cells.size_field`, with original cell IDs."""

    revision: str
    ids: Indices
    lengths: Points
    outside: float
    name: str | None
    unit: str | None
    _native: _meshers.CellSizeField

    def __call__(self, x: Points, y: Points, z: Points) -> Points:
        """Return the target length at each physical point."""
        return self._native(x, y, z)
