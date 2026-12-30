# Copyright (c) 2026 Kevin Marchais

"""Optional CUDA wall search for Meshers' unit-periodic spline example."""

from __future__ import annotations

from ctypes import CDLL, c_double, c_int, c_void_p
from typing import TYPE_CHECKING

import numpy as np
import warp as wp

if TYPE_CHECKING:
    from collections.abc import Callable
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
    kernel = CDLL(str(library.resolve(strict=True))).search_wall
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

    return prepare
