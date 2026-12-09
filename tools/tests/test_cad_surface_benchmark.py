# Copyright (c) 2026 Kevin Marchais

"""Checks of the geometry the CAD surface benchmark measures with."""

import numpy as np

from tools.cad_surface_benchmark import (
    curvature_segments,
    open_edges,
    orient_faces,
    point_triangle_distance,
    triangle_quality,
)

TETRAHEDRON = np.array([[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]])


def test_point_triangle_distance_covers_face_edge_and_corner_regions():
    a, b, c = np.eye(3)[[0]] * 0, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]])
    probes = np.array([[0.2, 0.2, 2.0], [0.5, -1.0, 0.0], [-3.0, -4.0, 0.0], [1.0, 1.0, 0.0]])
    n = len(probes)
    got = point_triangle_distance(probes, *(np.repeat(v, n, axis=0) for v in (a, b, c)))
    np.testing.assert_allclose(got, [2.0, 1.0, 5.0, np.sqrt(0.5)])


def test_open_edges_and_face_orientation():
    assert open_edges(TETRAHEDRON) == 0
    assert open_edges(TETRAHEDRON[:3]) == 3
    # One face flipped: orienting the faces against each other closes the surface.
    blocks = {1: TETRAHEDRON[:2], 2: TETRAHEDRON[2:3, ::-1], 3: TETRAHEDRON[3:]}
    assert open_edges(np.vstack(list(blocks.values()))) > 0
    triangles, tags = orient_faces(blocks)
    assert open_edges(triangles) == 0
    assert tags.tolist() == [1, 1, 2, 3]


def test_quality_and_curvature_segments():
    points = np.array([[0, 0, 0], [1, 0, 0], [0.5, np.sqrt(3) / 2, 0], [2, 0, 0]])
    np.testing.assert_allclose(triangle_quality(points, np.array([[0, 1, 2], [0, 1, 3]])), [1, 0])
    # With 16 segments the sag at the size cap is pi h / 64, under 5 % of h.
    assert curvature_segments(1.0, 0.05) == 16
