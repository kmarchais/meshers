# Copyright (c) 2026 Kevin Marchais

"""Check CUDA spline meshing against the same CPU gyroid."""

import logging
from argparse import ArgumentParser
from pathlib import Path

import meshers
import numpy as np

from .wall_search import DEFAULT_INTERIOR_FRACTION, wall_search


def compare(
    library: Path,
    cells: int,
    interior_fraction: float = DEFAULT_INTERIOR_FRACTION,
) -> None:
    """Compare final mesh arrays, including wall labels and periodic seams."""
    x, y, z = np.indices((16, 16, 16)) * (2 * np.pi / 16)
    coefficients = np.sin(x) * np.cos(y) + np.sin(y) * np.cos(z) + np.sin(z) * np.cos(x)

    def mesh(field: meshers.PeriodicSplineField) -> meshers.Mesh:
        return meshers.generate(
            field,
            cells=cells,
            periodic=(True, True, True),
            geometry_tolerance=0.02,
            expected_components=1,
        )

    cpu = mesh(meshers.PeriodicSplineField(coefficients))
    backend = wall_search(library, interior_fraction=interior_fraction)
    gpu = mesh(meshers.PeriodicSplineField(coefficients, wall_search=backend))
    for key in ("points", "tetrahedra", "surface", "boundary_tags", "constraint_masks"):
        np.testing.assert_array_equal(getattr(cpu, key), getattr(gpu, key))
    for original, accelerated in zip(cpu.periodic_pairs, gpu.periodic_pairs, strict=True):
        np.testing.assert_array_equal(original, accelerated)
    for key in ("volume", "minimum_mmg_quality", "sampled_surface_error", "sampled_coverage_error"):
        np.testing.assert_equal(cpu.diagnostics[key], gpu.diagnostics[key], err_msg=key)
    logging.getLogger(__name__).info(
        "Identical meshes with %d nodes and %d tetrahedra",
        len(cpu.points),
        len(cpu.tetrahedra),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("--cells", type=int, default=24)
    parser.add_argument(
        "--interior-fraction",
        type=float,
        default=DEFAULT_INTERIOR_FRACTION,
        help="GPU share of each color from 0 to 1",
    )
    args = parser.parse_args()
    compare(args.library, args.cells, args.interior_fraction)
