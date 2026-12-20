# Copyright (c) 2026 Kevin Marchais

"""Compare one bounded cylindrical rim edit against unchanged and regenerated meshes."""

import json
import sys
from functools import partial
from pathlib import Path

import cad_notch_fedoo as study
import cad_notch_rim_sizing as sizing
import numpy as np
from meshers import Mesh
from meshers.agent import Session, bundle
from OCP.gp import gp_Cylinder

MAX_PATCH_CELLS = 4096


def rim(mesh: Mesh, supports: list, *, project: bool = True) -> Mesh:
    """Split only the edges common to the cylindrical support and unloaded caps.

    Returns:
        Edited solver input with the original CAD face labels.
    """
    data = bundle(mesh, "mm")
    (tag,) = [k for k, s in enumerate(supports, 1) if isinstance(s, gp_Cylinder)]
    wall = supports[tag - 1]
    if project:
        data["cylinders"] = [
            {
                "tag": tag,
                "origin": wall.Location().Coord(),
                "axis": wall.Axis().Direction().Coord(),
                "radius": wall.Radius(),
                "tolerance": 1e-6,
            },
        ]
    faces = mesh.surface[mesh.boundary_tags == tag]
    edges = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    edges, count = np.unique(edges, axis=0, return_counts=True)
    z = mesh.points[edges, 2]
    selected = edges[(count == 1) & np.isclose(z[:, 0], z[:, 1], atol=1e-7)]
    session = Session(data)
    report = session.call("split", edges=selected.tolist(), max_cells=MAX_PATCH_CELLS)
    session.call("apply", proposal=report["proposal"])
    out = session.call("snapshot")
    return Mesh(
        np.asarray(out["points"]),
        np.asarray(out["cells"]),
        np.asarray(out["faces"]),
        np.asarray(out["tags"], dtype=np.uint32),
        (),
        {"split": report},
    )


def compare(references: Path, holdout: Path) -> list[dict]:
    """Run four routes per rotation at the existing study targets.

    Returns:
        Cost and accuracy including every missed target.
    """
    rows = []
    for shape, ext in [("release", "iges"), ("holdout", "step")]:
        for name, edit, sag, growth in [
            ("baseline", None, 0.0045, None),
            ("fixed_geometry", partial(rim, project=False), 0.0045, None),
            ("local", rim, 0.0045, None),
            ("regenerated", None, 0.0006, 0.24),
        ]:
            row = study.trial(
                shape,
                ext,
                "lattice-prism",
                None,
                holdout,
                references,
                sizing=(0.39, sag),
                rim_growth=growth,
                edit=edit,
                reference_levels=(17, 21),
            )
            reference = json.loads((references / "ref-21.json").read_text(encoding="utf-8"))
            rows.append({"shape": shape, "route": name, **sizing.assess(row, reference)})
    return rows


if __name__ == "__main__":
    sys.stdout.write(json.dumps(compare(Path(sys.argv[1]), Path(sys.argv[2]))) + "\n")
