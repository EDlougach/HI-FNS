"""Read and align time-dependent quantities from TRANSP CDF files."""

import numpy as np


_TIME_UNITS = {"s": 1.0, "sec": 1.0, "second": 1.0, "seconds": 1.0}


def read_variable(dataset, name, accepted_units, dimensions=None):
    if name not in dataset.variables:
        raise ValueError(f"TRANSP CDF is missing {name}.")
    var = dataset.variables[name]
    unit = str(getattr(var, "units", "")).lower().translate(str.maketrans("", "", " -^*\t"))
    if unit not in accepted_units:
        raise ValueError(f"Unsupported units on {name}: {getattr(var, 'units', '')!r}.")
    raw = var[:]
    if np.ma.is_masked(raw) or np.asarray(raw).dtype.kind not in "iuf":
        raise ValueError(f"{name} must contain finite unmasked numbers.")
    data = np.asarray(raw, dtype=float) * accepted_units[unit]
    if not np.all(np.isfinite(data)):
        raise ValueError(f"{name} must contain finite unmasked numbers.")
    actual = var.dimensions
    if dimensions is not None:
        if len(actual) != len(dimensions) or set(actual) != set(dimensions):
            raise ValueError(f"{name} has dimensions {actual}. Expected {dimensions}.")
        data = np.transpose(data, axes=[actual.index(dim) for dim in dimensions])
    return data, actual


def read_time(dataset, name):
    times, axes = read_variable(dataset, name, _TIME_UNITS)
    if len(axes) != 1 or not len(times) or not np.all(np.diff(times) > 0):
        raise ValueError(f"{name} must be a strictly increasing time vector.")
    dtype = dataset.variables[name].dtype
    precision = np.finfo(dtype).eps if np.issubdtype(dtype, np.floating) else np.finfo(float).eps
    return times, axes[0], precision


def time_weights(times, targets, precision, interpolation):
    # TRANSP may store single-precision times. Snap within their precision,
    # with a local cap so two distinct samples can never be interchanged.
    targets = targets.copy()
    right = np.minimum(np.searchsorted(times, targets), len(times) - 1)
    left = np.maximum(right - 1, 0)
    nearest = np.where(abs(times[right] - targets) < abs(times[left] - targets), right, left)
    tolerance = 2 * precision * np.maximum(1e-6, abs(times[nearest]))
    if len(times) > 1:
        gaps = np.diff(times)
        local_gaps = np.minimum(np.r_[np.inf, gaps], np.r_[gaps, np.inf])
        tolerance = np.minimum(tolerance, local_gaps[nearest] / 4)
    snap = abs(times[nearest] - targets) <= tolerance
    targets[snap] = times[nearest[snap]]
    if np.any((targets < times[0]) | (targets > times[-1])):
        raise ValueError("Rotation sample time is outside the TRANSP output window.")
    left = np.searchsorted(times, targets, side="right") - 1
    right = np.minimum(left + 1, len(times) - 1)
    widths = times[right] - times[left]
    alpha = np.zeros(len(targets))
    if interpolation == "linear":
        np.divide(targets - times[left], widths, where=widths > 0, out=alpha)
    return left, right, alpha


def interpolate_time(data, weights):
    left, right, alpha = weights
    if data.ndim == 2:
        alpha = alpha[:, None]
    return (1.0 - alpha) * data[left] + alpha * data[right]
