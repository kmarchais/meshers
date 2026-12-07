# Copyright (c) 2026 Kevin Marchais

"""Rigid placement of the independently seamed pressure fixture."""

import numpy as np

ORIGIN = np.array([-19.0, 27.0, -16.0])
AXIS = np.array([-2.0, 3.0, 7.0]) / np.sqrt(62)
RADIAL = np.array([3.0, 2.0, 0.0]) / np.sqrt(13)
FRAME = np.column_stack((RADIAL, np.cross(AXIS, RADIAL), AXIS))
OFFSET = 0.717
