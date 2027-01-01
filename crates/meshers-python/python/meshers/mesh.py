# Copyright (c) 2026 Kevin Marchais

"""Array-backed volume meshes and their boundary metadata."""

from dataclasses import dataclass
from importlib import import_module
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

from .cells import Tet4Cells
from .selection import Faces, Nodes, mesh_revision


class _BoundaryMethods:
    if TYPE_CHECKING:

        @property
        def surface(self) -> npt.NDArray[np.int64]: ...
        @property
        def boundary_tags(self) -> npt.NDArray[np.uint8] | npt.NDArray[np.uint32]: ...
        @property
        def constraint_masks(self) -> npt.NDArray[np.uint8] | npt.NDArray[np.uint32] | None: ...
        @property
        def constraint_names(self) -> tuple[str, ...]: ...
        @property
        def constraint_face_tags(self) -> tuple[int, ...]: ...

    def surface_for(self, name: str) -> npt.NDArray[np.int64]:
        """Return boundary faces assigned to a named constraint or CAD face.

        Returns:
            Face connectivity referencing ``points``.
        """
        return self.surface[self.constraint_face_mask(name)]

    def constraint_face_mask(self, name: str) -> npt.NDArray[np.bool_]:
        """Return a boolean mask in boundary face order.

        Raises:
            ValueError: The named constraint is absent.
        """
        if name not in self.constraint_names:
            msg = f"Unknown constraint: {name}"
            raise ValueError(msg)
        index = self.constraint_names.index(name)
        if self.constraint_face_tags:
            return self.boundary_tags == self.constraint_face_tags[index]
        if self.constraint_masks is None:
            msg = f"Unknown constraint: {name}"
            raise ValueError(msg)
        bit = 1 << index
        masks = self.constraint_masks[self.surface]
        corners = 4 if isinstance(self, HexMesh) else 3
        labels = np.bitwise_and.reduce(masks[:, :corners], axis=1, keepdims=True).ravel()
        return (labels & bit) != 0

    def _facet_edges(self) -> npt.NDArray[np.int64]:
        corners = self.surface[:, : 4 if isinstance(self, HexMesh) else 3]
        return np.sort(np.stack((corners, np.roll(corners, -1, axis=1)), axis=-1), axis=-1)

    @property
    def feature_edges(self) -> npt.NDArray[np.int64]:
        """Boundary edges shared by distinct CAD faces or two named constraints."""
        if self.constraint_face_tags:
            sides = self._facet_edges()
            edges, first, inverse = np.unique(
                sides.reshape(-1, 2),
                axis=0,
                return_index=True,
                return_inverse=True,
            )
            tags = np.repeat(self.boundary_tags, sides.shape[1])
            low = tags[first]
            high = low.copy()
            np.minimum.at(low, inverse, tags)
            np.maximum.at(high, inverse, tags)
            return edges[low != high]
        if self.constraint_masks is None:
            return np.empty((0, 2), dtype=np.int64)
        edges = np.unique(self._facet_edges().reshape(-1, 2), axis=0)
        common = self.constraint_masks[edges[:, 0]] & self.constraint_masks[edges[:, 1]]
        return edges[(common & (common - np.uint8(1))) != 0]

    def write_vtkhdf(self, path: str | Path, *, surface: bool = False) -> None:
        """Write a VTKHDF unstructured grid, with physical periodic shifts. Requires meshers[io].

        Quadratic cell Volume integrates the current curved mapping.
        CornerVolume and CornerMMGQuality identify the linear parent measures.
        Tet4 cells retain Volume and MMGQuality. Hex8 cells carry integrated Volume.

        Raises:
            ModuleNotFoundError: The optional VTK writer is unavailable.
        """
        try:
            writer = import_module("._vtkhdf", __package__)
        except ModuleNotFoundError as error:
            if (error.name or "").partition(".")[0] != "vtkmodules":
                raise
            msg = "VTKHDF export requires the meshers[io] extra"
            raise ModuleNotFoundError(msg, name=error.name) from error
        writer.write_grid(self, path, surface=surface)


@dataclass(frozen=True)
class Mesh(_BoundaryMethods):
    """Owned arrays and diagnostics for a tetrahedral mesh.

    Attributes:
        points: Float64 coordinates, shape ``(N, 3)``.
        tetrahedra: Int64 connectivity, shape ``(M, 4)`` or ``(M, 10)``.
        surface: Boundary triangles, shape ``(K, 3)`` or ``(K, 6)``.
        boundary_tags: Zero for implicit faces, 1 and 2 for x-/x+, then y and z. CAD meshes use the
            1-based imported face index.
        periodic_pairs: Three arrays of paired point IDs, one for each box axis.
            For scalar fields, every material-cap node is matched. Existing
            edge/corner images form complete constraint classes. A wall-only
            contact can lack an opposite image when that image has no
            tetrahedral material support.
        diagnostics: Integrated volume, corner-based MMG quality, timing,
            sampled error, evaluator and worker count. For Tet10, quadratic
            diagnostics also retain the linear parent's volume.
        parameters: Parameter coordinates for mapped intersections, otherwise None.
        constraint_masks: Bit j marks membership in constraint j, otherwise None.
        constraint_names: Names corresponding to the constraint-mask bits.
        constraint_face_tags: When present, the CAD boundary tag for each constraint name.
        periodic_transforms: Three low-to-high rigid 4x4 transforms for intersections.
            For mapped meshes, use these to rotate vector degrees of freedom; the
            exported PeriodicShift alone only describes point displacement.

    Arrays remain mutable even though the container is frozen. Editing coordinates
    or connectivity can invalidate quality values and periodic metadata.
    """

    points: npt.NDArray[np.float64]
    tetrahedra: npt.NDArray[np.int64]
    surface: npt.NDArray[np.int64]
    boundary_tags: npt.NDArray[np.uint8] | npt.NDArray[np.uint32]
    periodic_pairs: tuple[npt.NDArray[np.int64], ...]
    diagnostics: dict
    parameters: npt.NDArray[np.float64] | None = None
    constraint_masks: npt.NDArray[np.uint8] | npt.NDArray[np.uint32] | None = None
    constraint_names: tuple[str, ...] = ()
    periodic_transforms: npt.NDArray[np.float64] | None = None
    constraint_face_tags: tuple[int, ...] = ()

    @property
    def cells(self) -> Tet4Cells:
        """Inspect or select linear tetrahedra in solver row order."""
        return Tet4Cells(self)

    @property
    def revision(self) -> str:
        """Content ID for the current coordinates, topology and solver labels."""
        return mesh_revision(self)

    @property
    def faces(self) -> Faces:
        """Select Tet4 boundary triangles in surface order."""
        return Faces(self)

    @property
    def nodes(self) -> Nodes:
        """Select Tet4 points in solver order."""
        return Nodes(self)


@dataclass(frozen=True)
class HexMesh(_BoundaryMethods):
    """Trilinear cells and oriented boundary quads in VTK node order."""

    points: np.ndarray
    hexahedra: np.ndarray
    surface: np.ndarray
    boundary_tags: np.ndarray
    periodic_pairs: tuple[np.ndarray, ...]
    diagnostics: dict
    constraint_masks: np.ndarray
    constraint_names: tuple[str, ...]
    parameters: None = None
    periodic_transforms: None = None
    constraint_face_tags: tuple[int, ...] = ()
