# Copyright (c) 2026 Kevin Marchais

"""Export a result without reference answers and cross-check free-cap tractions."""

import json
import sys
from pathlib import Path

import cad_notch_fedoo as study
import numpy as np
from cad_notch_fedoo import _TRI_BARY, _TRI_WEIGHTS, _fedoo  # ruff: ignore[import-private-name] - Replay the exact study solve and face quadrature.
from meshers import Mesh
from meshers.agent import Session, bundle
from OCP.gp import gp_Cylinder


def check_bands(data: dict, reference: dict) -> None:
    """Integrate native unsmoothed tractions over the study's sampled face bands."""
    values = Session(data).call("face_traction")["values"]
    valid = np.array([v is not None for v in values])
    p = np.asarray(data["points"])[np.asarray(data["faces"])[valid]]
    t = np.asarray(values, dtype=float)[valid]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2
    x, y, _ = np.moveaxis(_TRI_BARY @ p, -1, 0)
    radius = np.hypot(x - 4, y)
    bands = {
        "notch rim": (radius >= study.fields.MIN_PROBE_RADIUS) & (radius <= study.RIM_OUTER_RADIUS),
        "straight cap edge": (y >= study.STRAIGHT_BAND_Y)
        & (x >= 1)
        & (x <= study.STRAIGHT_BAND_END_X),
    }
    for name, mask in bands.items():
        w = area * (mask @ _TRI_WEIGHTS)
        np.testing.assert_allclose(
            np.sqrt(np.average(t**2, weights=w)),
            reference[name]["rms_MPa"],
            rtol=1e-10,
        )


def export(path: Path) -> dict:
    """Generate the release IGES input and a revision-matched Fedoo result.

    Returns:
        Independent solver diagnostics for the reviewer.
    """

    def solve(  # ruff: ignore[too-many-arguments, too-many-positional-arguments] - The benchmark passes mesh and CAD data positionally.
        points: np.ndarray,
        cells: np.ndarray,
        faces: np.ndarray,
        tags: np.ndarray,
        supports: list,
        generation: float,
        _bounds: dict,
    ) -> dict:
        reactions = []
        u, sigma, report = _fedoo(points, cells, faces, tags, supports, reactions=reactions)
        caps = [
            i
            for i, s in enumerate(supports, 1)
            if not isinstance(s, gp_Cylinder)
            and abs(s.Axis().Direction().Z()) >= study.fields.bending.AXIAL_ALIGNMENT
        ]
        data = bundle(Mesh(points, cells, faces, tags, (), {}), "mm")
        data["analysis"] = {
            "revision": 0,
            "load_case": "notch bending",
            "step": "static",
            "precision": str(sigma.dtype),
            "converged": True,
            "frame": "global",
            "stress_location": "raw_cell",
            "stress_unit": "MPa",
            "free_tags": caps,
            "forces": reactions,
            "force_unit": "N",
            "stress": list(enumerate(sigma.tolist())),
            "displacement": list(enumerate(u.tolist())),
        }
        session = Session(data)
        cap = session.call("face_traction")
        owners = np.asarray(cap["owners"])
        center = points[faces].mean(axis=1)
        pick = (tags == caps[0]) & (
            np.hypot(center[:, 0] - 4, center[:, 1]) <= study.RIM_OUTER_RADIUS
        )
        data["selection"] = owners[pick].tolist()
        reference = study.cap_traction(points, cells, faces, tags, supports, sigma)
        check_bands(data, reference)
        with path.open("x", encoding="utf-8") as file:
            json.dump(data, file, allow_nan=False)
        return {**report, "cells": len(cells), "generation_s": generation, "bands": reference}

    return study.transfer.measure(
        "release",
        "iges",
        0,
        path.parent,
        settings=[("lattice-prism", 0.39, 0.0045)],
        solve=solve,
        order=1,
    )


if __name__ == "__main__":
    sys.stdout.write(json.dumps(export(Path(sys.argv[1]))) + "\n")
