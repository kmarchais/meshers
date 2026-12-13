# Copyright (c) 2026 Kevin Marchais

"""Conforming Voronoi and Laguerre partitions of linear tetrahedral solids."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import _meshers
from .mesh import Mesh


@dataclass(frozen=True)
class Partition:
    """A Tet4 mesh with one zero-based site ID per cell in ``regions``.

    Each row of ``interfaces`` gives three shared node IDs. The triangle
    normal points from the lower to the higher site ID in the corresponding
    row of ``interface_regions``. Only exterior triangles appear in ``surface``.
    """

    points: NDArray[np.float64]
    tetrahedra: NDArray[np.int64]
    surface: NDArray[np.int64]
    boundary_tags: NDArray[np.uint8] | NDArray[np.uint32]
    regions: NDArray[np.uint32]
    interfaces: NDArray[np.int64]
    interface_regions: NDArray[np.uint32]
    periodic_pairs: tuple[NDArray[np.int64], ...] = ()


def partition_laguerre(
    mesh: Mesh,
    sites: ArrayLike,
    weights: ArrayLike | None = None,
    *,
    periodic: tuple[bool, bool, bool] | None = None,
    max_surface_displacement: float | None = None,
) -> Partition:
    """Cut a Tet4 mesh into grains with shared triangle faces.

    A failed geometric consistency check raises ``MeshingError``.

    Args:
        mesh: Positive linear tetrahedra and their complete exterior surface.
        sites: Distinct Cartesian centers with shape (N, 3).
        weights: One power weight per site. Use squared radii for sphere
            packings. Omitting weights gives the ordinary Voronoi diagram.
        periodic: Repeat sites along selected bounding-box axes. Defaults to
            axes with paired input nodes. Every input point must belong to a
            tetrahedron and opposite caps must match. Seam
            vertices stay fixed during improvement. The returned pairs run
            from low to high. An interface on a seam uses the lower region's
            outward face and its paired copy remains on the exterior skin.
        max_surface_displacement: Leave unset for an exact subdivision. Pass
            zero to improve interior elements while fixing all exterior nodes.
            A positive value bounds cumulative exterior vertex travel in
            physical units. Boundary contractions and tangential moves can
            change the solid volume and individual grain volumes.

    Returns:
        The partition of the input polyhedral solid. A site with an empty
        grain keeps its index and has no corresponding tetrahedra.

    Raises:
        ValueError: Invalid inputs or unsupported mesh metadata.
    """
    if len(mesh.periodic_pairs) not in {0, 3}:
        msg = "Expected three pair arrays or an empty tuple for a nonperiodic mesh"
        raise ValueError(msg)
    if mesh.parameters is not None or mesh.constraint_masks is not None:
        msg = "Mapped coordinates and constraint masks are unsupported"
        raise ValueError(msg)
    if mesh.boundary_tags.shape != (len(mesh.surface),):
        msg = "Expected one boundary tag per exterior triangle"
        raise ValueError(msg)
    centers = np.asarray(sites, dtype=np.float64)
    if centers.ndim != mesh.points.ndim or centers.shape[1:] != mesh.points.shape[1:]:
        msg = "Expected site coordinates of shape (N, 3)"
        raise ValueError(msg)
    power = np.zeros(len(centers)) if weights is None else np.asarray(weights, dtype=np.float64)
    if power.shape != (len(centers),):
        msg = "Expected one weight per site"
        raise ValueError(msg)
    axes = np.asarray(
        periodic
        if periodic is not None
        else [bool(len(v)) for v in mesh.periodic_pairs] or [False] * 3,
    )
    if axes.shape != (3,) or axes.dtype != np.bool_:
        msg = "Expected three boolean periodic flags"
        raise ValueError(msg)
    count = len(centers)
    if axes.any():
        lo = mesh.points.min(axis=0)
        length = np.ptp(mesh.points, axis=0)
        if np.any(length[axes] <= 0):
            msg = "Expected positive periodic lengths"
            raise ValueError(msg)
        centers = centers.copy()
        centers[:, axes] = lo[axes] + (centers[:, axes] - lo[axes]) % length[axes]
        shifts = list(product(*[(-1, 0, 1) if flag else (0,) for flag in axes]))
        centers = np.concatenate([centers + length * shift for shift in shifts])
        power = np.tile(power, len(shifts))
    improvement = None
    if max_surface_displacement is not None:
        improvement = (np.asarray(mesh.boundary_tags, dtype=np.uint32), max_surface_displacement)
    result = _meshers.partition_laguerre(
        mesh.points,
        mesh.tetrahedra,
        mesh.surface,
        centers,
        power,
        ((bool(axes[0]), bool(axes[1]), bool(axes[2])), count),
        improvement,
    )
    return Partition(
        points=result["points"],
        tetrahedra=result["tetrahedra"],
        surface=result["surface"],
        boundary_tags=mesh.boundary_tags[result["surface_parents"]],
        regions=result["regions"],
        interfaces=result["interfaces"],
        interface_regions=result["interface_regions"],
        periodic_pairs=tuple(result["periodic_pairs"]),
    )
