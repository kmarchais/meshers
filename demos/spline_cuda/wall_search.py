# Copyright (c) 2026 Kevin Marchais

"""Optional CUDA wall search for Meshers' unit-periodic spline example."""

from __future__ import annotations

import math
from ctypes import CDLL, c_double, c_int, c_void_p
from typing import TYPE_CHECKING

import numpy as np
import warp as wp

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence
    from pathlib import Path

    from numpy.typing import NDArray

DEFAULT_INTERIOR_FRACTION = 0.25
TRIAL_COUNT = 13
TRIAL_WIDTH = 5
INDEX_LIMIT = np.iinfo(np.int32).max


def wall_search(
    library: Path,
    device: str = "cuda:0",
    *,
    interior_fraction: float = DEFAULT_INTERIOR_FRACTION,
) -> Callable:
    """Load a trusted local build of the CUDA search and bind its stream.

    The GPU checks wall moves and a fraction of the interior in parallel
    with CPU work. Use zero for CPU interiors or one for all free vertices.

    Returns:
        A factory for the optional wall_search argument of PeriodicSplineField.

    Raises:
        ValueError: For a non-CUDA device or a fraction outside [0, 1].
    """
    if not 0 <= interior_fraction <= 1:
        msg = "Interior fraction must be in [0, 1]"
        raise ValueError(msg)
    dll = CDLL(str(library.resolve(strict=True)))
    kernel = dll.optimize_vertices
    kernel.argtypes = [
        c_void_p,
        c_void_p,
        c_int,
        c_double,
        c_void_p,
        c_void_p,
        c_void_p,
        c_void_p,
        c_void_p,
        c_int,
        c_double,
        c_double,
        c_int,
        c_void_p,
        c_void_p,
        c_void_p,
        c_int,
        c_double,
        c_int,
        c_void_p,
    ]
    kernel.restype = c_int
    if not wp.get_device(device).is_cuda:
        msg = "Wall search requires a CUDA device"
        raise ValueError(msg)

    return _Stages(dll, device, interior_fraction)


class _Vertices:
    """Hold one immutable topology through all colors of an optimization stage."""

    def __init__(
        self,
        owner: _Stages,
        field: tuple[NDArray[np.float64], int, float],
        topology: Sequence[NDArray[np.int32]],
        checks: tuple[float, bool] = (-1.0, False),
    ) -> None:
        padded, self.size, self.scale = field
        self.owner = owner
        self.checks = checks
        records, cells, faces, *index = topology
        self.interior_fraction = owner.interior_fraction if index else 0.0
        rings = records.reshape(-1, 5)
        self.wall = rings[:, 3] != rings[:, 4]
        with wp.ScopedDevice(owner.device):
            self.spline = wp.array(padded, dtype=wp.float64)
            self.rings = wp.array(records, dtype=wp.int32)
            self.cells = wp.array(cells, dtype=wp.int32)
            self.faces = wp.array(faces, dtype=wp.int32)
            self.edges = wp.empty(2 * (faces.size // 3), dtype=wp.float64)
            self.index = wp.array(index[0], dtype=wp.int32) if index else None

    def __call__(
        self,
        points: NDArray[np.float64],
        ids: NDArray[np.uintp],
        h: float,
        weight: float,
        iteration: int,
    ) -> NDArray[np.float64]:
        # Only wall trials need the thirteen projected candidate slots.
        wall = self.wall[ids]
        order = np.concatenate((np.flatnonzero(wall), np.flatnonzero(~wall)))
        count = int(wall.sum())
        with wp.ScopedDevice(self.owner.device):
            vertices = wp.array(points, dtype=wp.float64)
            active = wp.array(ids[order].astype(np.int32), dtype=wp.int32)
            trials = wp.empty(count * TRIAL_COUNT * TRIAL_WIDTH, dtype=wp.float64)
            result = wp.empty((len(ids), 3), dtype=wp.float64)
            self.owner.optimize(
                self.spline.ptr,
                self.size,
                self.scale,
                self.rings.ptr,
                self.cells.ptr,
                self.faces.ptr,
                vertices.ptr,
                active.ptr,
                count,
                h,
                weight,
                iteration,
                trials.ptr,
                result.ptr,
                self.index.ptr if self.index is not None else None,
                len(ids) - count,
                *self.checks,
                self.edges.ptr,
            )
            sorted_points = result.numpy()
        positions = np.empty_like(sorted_points)
        positions[order] = sorted_points
        return positions


class _Stages:
    """Bind the auxiliary kernels to the same device as wall optimization."""

    def __init__(self, library: CDLL, device: str, interior_fraction: float) -> None:
        self.interior_fraction = interior_fraction
        self.device = device
        self._lib = library
        spline = [c_void_p, c_void_p, c_int, c_double]
        library.screen_lattice.argtypes = [
            *spline,
            c_void_p,
            c_int,
            c_int,
            c_int,
            c_int,
            c_double,
            c_void_p,
        ]
        library.cut_edges.argtypes = [*spline, c_void_p, c_int, c_void_p]
        library.match_faces.argtypes = [c_void_p, c_void_p, c_int, c_void_p, c_void_p, c_void_p]
        library.screen_wall.argtypes = [
            *spline,
            c_void_p,
            c_void_p,
            c_int,
            c_double,
            c_double,
            c_void_p,
        ]
        library.coverage_grid.argtypes = [*spline, c_int, c_int, c_int, c_void_p]

    def __call__(
        self,
        padded: NDArray[np.float64],
        size: int,
        scale: float,
        *topology: NDArray[np.uintp],
    ) -> Callable:
        if padded.size > INDEX_LIMIT or any(
            a.size and int(np.max(a)) > INDEX_LIMIT for a in topology
        ):
            msg = "Spline and mesh indices must fit in int32"
            raise OverflowError(msg)
        return _Vertices(self, (padded, size, scale), [a.astype(np.int32) for a in topology])

    def prepare_vertices(
        self,
        padded: NDArray[np.float64],
        size: int,
        scale: float,
        topology: Sequence[NDArray[np.int32]],
        checks: tuple[float, bool],
    ) -> _Vertices:
        """Bind the host's surface tolerance and orientation guard to this topology.

        Returns:
            The per-color engine for both wall and interior vertices.
        """
        return _Vertices(self, (padded, size, scale), topology, checks)

    def optimize(self, *args: object) -> None:
        """Run the vertex kernels in the current stream."""
        self._launch(self._lib.optimize_vertices, *args)

    @staticmethod
    def _launch(kernel: Callable, *args: object) -> None:
        status = kernel(wp.get_stream().cuda_stream, *args)
        if status:
            msg = f"CUDA spline kernel failed with status {status}"
            raise RuntimeError(msg)

    def gaps_clear(
        self,
        padded: NDArray[np.float64],
        field: tuple[int, float],
        points: NDArray[np.float64],
        cells: Sequence[int],
        limits: tuple[int, float],
    ) -> bool:
        """Check the background edges before allocating tetrahedra.

        Returns:
            True when none of the sampled edges needs gap refinement.
        """
        with wp.ScopedDevice(self.device):
            spline = wp.array(padded, dtype=wp.float64)
            vertices = wp.array(points, dtype=wp.float64)
            retry = wp.zeros(1, dtype=wp.int32)
            self._launch(
                self._lib.screen_lattice,
                spline.ptr,
                *field,
                vertices.ptr,
                *cells,
                *limits,
                retry.ptr,
            )
            return not retry.numpy()[0]

    def crossings(
        self,
        padded: NDArray[np.float64],
        size: int,
        scale: float,
        rows: NDArray[np.float64],
    ) -> NDArray[np.float64]:
        """Compute one bracketed zero per edge, in insertion order.

        Returns:
            One xyz position per edge.
        """
        with wp.ScopedDevice(self.device):
            spline = wp.array(padded, dtype=wp.float64)
            edges = wp.array(rows, dtype=wp.float64)
            count = rows.size // 8
            result = wp.empty((count, 3), dtype=wp.float64)
            self._launch(self._lib.cut_edges, spline.ptr, size, scale, edges.ptr, count, result.ptr)
            return result.numpy()

    def face_mates(self, cells: NDArray[np.int32]) -> NDArray[np.int32]:
        """Pair tetrahedral faces by vertex IDs.

        Returns:
            Mate indices, with -1 for each exterior face.
        """
        with wp.ScopedDevice(self.device):
            count = cells.size
            tets = wp.array(cells, dtype=wp.int32)
            keys = wp.zeros(count, dtype=wp.uint64)
            owners = wp.zeros(count, dtype=wp.int32)
            mates = wp.full(count, -1, dtype=wp.int32)
            self._launch(self._lib.match_faces, tets.ptr, count, keys.ptr, owners.ptr, mates.ptr)
            return mates.numpy()

    def resolved(  # ruff: ignore[too-many-arguments, too-many-positional-arguments] - Positional ABI of the Rust surface check.
        self,
        padded: NDArray[np.float64],
        size: int,
        scale: float,
        points: NDArray[np.float64],
        faces: NDArray[np.int32],
        tolerance: float,
        cosine: float,
    ) -> bool:
        """Check whether the surface already satisfies the refinement criteria.

        Returns:
            True if the host can skip splitting this round.
        """
        with wp.ScopedDevice(self.device):
            spline = wp.array(padded, dtype=wp.float64)
            vertices = wp.array(points, dtype=wp.float64)
            triangles = wp.array(faces, dtype=wp.int32)
            retry = wp.zeros(1, dtype=wp.int32)
            self._launch(
                self._lib.screen_wall,
                spline.ptr,
                size,
                scale,
                vertices.ptr,
                triangles.ptr,
                faces.size // 3,
                tolerance,
                cosine,
                retry.ptr,
            )
            return not retry.numpy()[0]

    def coverage(
        self,
        padded: NDArray[np.float64],
        size: int,
        scale: float,
        grid: Sequence[int],
    ) -> NDArray[np.float32]:
        """Sample the validation grid with x varying fastest.

        Returns:
            Flat residuals in the storage precision of the host grid.
        """
        with wp.ScopedDevice(self.device):
            spline = wp.array(padded, dtype=wp.float64)
            samples = wp.empty(math.prod(grid), dtype=wp.float32)
            self._launch(self._lib.coverage_grid, spline.ptr, size, scale, *grid, samples.ptr)
            return samples.numpy()
