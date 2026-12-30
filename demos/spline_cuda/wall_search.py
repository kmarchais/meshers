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

TRIAL_COUNT = 13
TRIAL_WIDTH = 5
INDEX_LIMIT = np.iinfo(np.int32).max


def wall_search(library: Path, device: str = "cuda:0") -> Callable:
    """Load a trusted local build of the CUDA search and bind its stream.

    Returns:
        A factory for the optional wall_search argument of PeriodicSplineField.

    Raises:
        ValueError: If the selected Warp device is not a CUDA device.
    """
    dll = CDLL(str(library.resolve(strict=True)))
    kernel = dll.search_wall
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
    ]
    kernel.restype = c_int
    if not wp.get_device(device).is_cuda:
        msg = "Wall search requires a CUDA device"
        raise ValueError(msg)

    def upload(indices: NDArray[np.uintp]) -> wp.array:
        if indices.size and int(np.max(indices)) > INDEX_LIMIT:
            msg = "Mesh indices must fit in int32"
            raise OverflowError(msg)
        return wp.array(indices.astype(np.int32), dtype=wp.int32)

    def prepare(
        padded: NDArray[np.float64],
        size: int,
        scale: float,
        *topology: NDArray[np.uintp],
    ) -> Callable:
        """Upload each new topology once, including any refinement.

        Returns:
            A callable for the current mesh stage.

        Raises:
            OverflowError: If the spline cannot be indexed using int32.
        """
        if padded.size > INDEX_LIMIT:
            msg = "Spline indices must fit in int32"
            raise OverflowError(msg)
        with wp.ScopedDevice(device):
            spline = wp.array(padded, dtype=wp.float64)
            rings, tetrahedra, triangles = map(upload, topology)

        def propose(
            points: NDArray[np.float64],
            ids: NDArray[np.uintp],
            h: float,
            weight: float,
            iteration: int,
        ) -> NDArray[np.float64]:
            count = len(ids)
            with wp.ScopedDevice(device):
                vertices = wp.array(points, dtype=wp.float64)
                active = upload(ids)
                trials = wp.empty(count * TRIAL_COUNT * TRIAL_WIDTH, dtype=wp.float64)
                result = wp.empty((count, 3), dtype=wp.float64)
                status = kernel(
                    wp.get_stream().cuda_stream,
                    spline.ptr,
                    size,
                    scale,
                    rings.ptr,
                    tetrahedra.ptr,
                    triangles.ptr,
                    vertices.ptr,
                    active.ptr,
                    count,
                    h,
                    weight,
                    iteration,
                    trials.ptr,
                    result.ptr,
                )
                if status:
                    msg = f"CUDA wall search failed with status {status}"
                    raise RuntimeError(msg)
                return result.numpy()

        return propose

    return _Stages(dll, device, prepare)


class _Stages:
    """Bind the auxiliary kernels to the same device as wall optimization."""

    def __init__(self, library: CDLL, device: str, prepare: Callable) -> None:
        self._device = device
        self._prepare = prepare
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

    def __call__(self, *args: object) -> Callable:
        return self._prepare(*args)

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
        with wp.ScopedDevice(self._device):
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
        with wp.ScopedDevice(self._device):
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
        with wp.ScopedDevice(self._device):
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
        with wp.ScopedDevice(self._device):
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
        with wp.ScopedDevice(self._device):
            spline = wp.array(padded, dtype=wp.float64)
            samples = wp.empty(math.prod(grid), dtype=wp.float32)
            self._launch(self._lib.coverage_grid, spline.ptr, size, scale, *grid, samples.ptr)
            return samples.numpy()
