# Copyright (c) 2026 Kevin Marchais

"""Separate the clamp/bore junction from the rest of each refinement band."""

from __future__ import annotations

import json
import sys
from pathlib import Path

from cad_sleeve_pressure import meridian
from pueue_progress import Job

BAND_RADIUS_MM = 2.5
BAND_HEIGHT_MM = 0.5


def main() -> None:
    """Write reference compliance for each refinement region."""
    regions = {
        "junction": lambda r, z: (r < BAND_RADIUS_MM) & (z < BAND_HEIGHT_MM),
        "remaining_clamp": lambda r, z: (r >= BAND_RADIUS_MM) & (z < BAND_HEIGHT_MM),
        "remaining_bore": lambda r, z: (r < BAND_RADIUS_MM) & (z >= BAND_HEIGHT_MM),
    }
    values = {}
    with Job(parts=list(regions)) as job:
        for name, region in regions.items():
            with job.part(name) as part:
                values[name] = []
                for i, level in enumerate((3, 4)):
                    part.update(i / 2, "Refine meridian", level=level, force=True)
                    values[name].append(meridian(level, region))
    Path(sys.argv[1]).write_text(json.dumps(values, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
