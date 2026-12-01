# Copyright (c) 2026 Kevin Marchais

"""MMG quality factors for an oriented shell triangle and its fan anchor."""

import numpy as np


def factors(triangles, anchor):
    a, b, c = triangles.transpose(1, 0, 2)
    cross = np.cross(b - a, c - a)
    twice_area = np.linalg.norm(cross, axis=1)
    edges2 = ((b - a) ** 2 + (c - b) ** 2 + (a - c) ** 2).sum(axis=1)
    offset = triangles.mean(axis=1) - anchor
    height = (offset * cross).sum(axis=1) / twice_area
    # Sum of all six squared edges if the apex projects onto the centroid.
    centered = 4 * edges2 / 3 + 3 * height**2
    actual = 4 * edges2 / 3 + 3 * (offset**2).sum(axis=1)
    shape = 2 * np.sqrt(3) * twice_area / edges2
    height_factor = 6 * edges2 * height / centered**1.5
    offset_factor = (centered / actual) ** 1.5
    return height, np.column_stack((shape, height_factor, offset_factor))


def centroid_candidate(points, shell, anchor, altitude, tolerance, *, normal_trial=False):
    triangles = points[shell]
    _, before = factors(triangles, anchor)
    if normal_trial:
        # Increase signed height at the lowest-quality shell facet.
        a, b, c = triangles[before.prod(axis=1).argmin()]
        normal = np.cross(b - a, c - a)
        candidate = anchor - 0.5 * altitude * normal / np.linalg.norm(normal)
    else:
        candidate = points[np.unique(shell)].mean(axis=0)
    heights, after = factors(triangles, candidate)
    old, new = before.prod(axis=1), after.prod(axis=1)
    if heights.min() <= tolerance:
        return anchor, altitude, "visibility"
    if new.min() < old.min():
        return anchor, altitude, "minimum_quality"
    if np.percentile(new, 5) <= np.percentile(old, 5):
        return anchor, altitude, "piece_p05"
    return candidate, float(heights.min()), "moved"


def diagnose(points, cells):
    _, terms = factors(points[cells[:, 1:4]], points[cells[:, 0]])
    quality = terms.prod(axis=1)
    tail = terms[quality <= np.percentile(quality, 5)]
    return dict(
        p05=float(np.percentile(quality, 5)),
        tail_count=len(tail),
        tail_median_factors=np.median(tail, axis=0).tolist(),
        tail_smallest_factor_counts=np.bincount(tail.argmin(axis=1), minlength=3).tolist(),
    )
