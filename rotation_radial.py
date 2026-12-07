"""Common normalized-poloidal-flux shell geometry for rotation imports."""

import numpy as np


def psi_edges(values, name):
    """Read strictly increasing normalized flux edges including axis and LCFS."""
    if not isinstance(values, list) or not all(type(value) in (int, float) for value in values):
        raise ValueError(f"{name} must be an array of numbers.")
    array = np.asarray(values, dtype=float)
    if len(array) < 2 or array[0] != 0 or array[-1] != 1 or not np.all(np.diff(array) > 0):
        raise ValueError(f"{name} must strictly increase from 0 to 1.")
    return array


def overlap_weights(source, target):
    """Return the fraction of each source shell that maps to each target shell."""
    lower = np.maximum(source[:-1, None], target[:-1])
    upper = np.minimum(source[1:, None], target[1:])
    return np.maximum(upper - lower, 0.0) / np.diff(source)[:, None]
