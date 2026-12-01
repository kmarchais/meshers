# Copyright (c) 2026 Kevin Marchais
"""Replay the tilted Lamé test at both sides of the circular seam."""

import json
import math
import tempfile
from pathlib import Path
from unittest.mock import patch

import meshers
from OCP.IGESControl import IGESControl_Writer
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer

from benchmarks.cad.fixtures.generate import _tilted_tube
from demos.solver import cad_annular_hex8 as pressure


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
                    row = pressure._measure(path, 0.6)
                budget = row["hex8"]
                options = {"method": "annular-hex8", "size": 0.6}
                exact = meshers.generate_cad(path, max_tetrahedra=budget, **options)
                assert len(exact.hexahedra) == budget
                try:
                    meshers.generate_cad(path, max_tetrahedra=budget - 1, **options)
                except ValueError as exc:
                    assert "budget" in str(exc)
                else:
                    raise AssertionError("Undersized budget accepted")
                print(json.dumps({"phase_rad": phase, **row}), flush=True)
                assert row["accepted"] and row["minimum_jacobian_bound"] > 0


if __name__ == "__main__":
    main()
