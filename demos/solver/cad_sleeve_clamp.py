# Copyright (c) 2026 Kevin Marchais

"""Separate the clamp/bore junction from the rest of each refinement band."""

import json
import sys
from pathlib import Path

from pueue_progress import Job

from cad_sleeve_pressure import meridian


def main():
    regions = {
        "junction": lambda r, z: (r < 2.5) & (z < 0.5),
        "remaining_clamp": lambda r, z: (r >= 2.5) & (z < 0.5),
        "remaining_bore": lambda r, z: (r < 2.5) & (z >= 0.5),
    }
    values = {}
    with Job(parts=list(regions)) as job:
        for name, region in regions.items():
            with job.part(name) as part:
                values[name] = []
                for i, level in enumerate((3, 4)):
                    part.update(i / 2, "Refine meridian", level=level, force=True)
                    values[name].append(meridian(level, region))
    Path(sys.argv[1]).write_text(json.dumps(values, indent=2) + "\n")


if __name__ == "__main__":
    main()
