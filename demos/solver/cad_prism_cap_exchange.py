# Copyright (c) 2026 Kevin Marchais
"""Substitute one IGES boundary point at a time into the release STEP cap."""

import json
from pathlib import Path

import numpy as np
from meshers import _cad_profile, _meshers
from tools.cad_benchmark import FIXTURES


def in_edge_frame(path):
    profile = list(_cad_profile.read_profile(path, 4, 100000))
    xy = np.array(profile[4])
    a, b = profile[5][0]
    axis = xy[b] - xy[a]
    axis /= np.linalg.norm(axis)
    rotation = np.array([axis, [-axis[1], axis[0]]])
    basis = np.array(profile[1:3])
    profile[0] += xy[a] @ basis
    profile[1:3] = rotation @ basis
    profile[4] = (xy - xy[a]) @ rotation.T
    return profile


def count(profile):
    mesh = _meshers.mesh_cad_prism(*profile, 4, 100000, None, 1)
    return len(mesh["tetrahedra"]) // 3


def compare():
    step, iges = (in_edge_frame(FIXTURES / f"rotated-notch.{ext}") for ext in ("step", "iges"))
    assert step[5:] == iges[5:]
    before = step[4].copy()
    baseline = count(step)
    changed = []
    for i, point in enumerate(iges[4]):
        step[4][i] = point
        n = count(step)
        if n != baseline:
            changed.append(
                dict(vertex=i, displacement_mm=(point - before[i]).tolist(), triangles=n)
            )
        step[4][i] = before[i]
    return dict(
        points=len(before),
        step_triangles=baseline,
        iges_triangles=count(iges),
        max_component_delta_mm=float(np.abs(before - iges[4]).max()),
        changed=changed,
    )


if __name__ == "__main__":
    print(json.dumps(compare()))
