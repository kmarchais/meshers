# Copyright (c) 2026 Kevin Marchais
"""Replay the tilted Lamé test at both sides of the circular seam."""

import math
import tempfile
from pathlib import Path
from unittest.mock import patch

import meshers
import numpy as np
from OCP.IGESControl import IGESControl_Writer
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer

from benchmarks.cad.fixtures.generate import _tilted_tube  # ruff: ignore[import-private-name] - Replay the archived tilted fixture and pressure acceptance test.
from demos.solver import cad_annular_hex8 as pressure
from demos.solver.reporting import write_json_line


def main() -> None:
    """Check public budgets and the archived pressure acceptance limits."""
    with tempfile.TemporaryDirectory() as folder:
        for phase in (0.0, 1e-5, math.tau - 1e-5, 0.717):
            solid = _tilted_tube(phase)
            step = STEPControl_Writer()
            step.Transfer(solid, STEPControl_AsIs)
            iges = IGESControl_Writer("MM", 1)
            iges.AddShape(solid)
            for ext, writer in (("step", step), ("iges", iges)):
                path = Path(folder) / f"tilted-offset-tube.{ext}"
                writer.Write(str(path))
                with patch.object(pressure, "OFFSET", phase):
                    row = pressure._measure(path, 0.6)  # ruff: ignore[private-member-access] - Replay the archived tilted fixture and pressure acceptance test.
                budget = row["hex8"]
                options = {"method": "annular-hex8", "size": 0.6}
                exact = meshers.generate_cad(path, max_tetrahedra=budget, **options)
                np.testing.assert_equal(len(exact.hexahedra), budget)
                with np.testing.assert_raises_regex(ValueError, "budget"):
                    meshers.generate_cad(path, max_tetrahedra=budget - 1, **options)
                write_json_line({"phase_rad": phase, **row})
                np.testing.assert_equal(row["accepted"], desired=True)
                np.testing.assert_array_less(0, row["minimum_jacobian_bound"])


if __name__ == "__main__":
    main()
