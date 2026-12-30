"""Shared contracts. All physical dimensions use Z, Y, X in micrometres."""
import numpy as np


def spacing(values):
    s = np.asarray(values, dtype=float)
    if s.shape != (3,) or not np.isfinite(s).all() or (s <= 0).any():
        raise ValueError("spacing must contain three positive finite values in ZYX order")
    return s


def array(value, ndim=3):
    a = np.asarray(value)
    if a.ndim != ndim or not a.size or a.dtype.kind not in "buif":
        raise ValueError(f"expected a nonempty {ndim}D real numeric array")
    if a.dtype.kind == "f" and not np.isfinite(a).all():
        raise ValueError("image contains NaN or infinity")
    return a


def mask(value):
    a = array(value)
    if a.dtype.kind != "b" and not ((a == 0) | (a == 1)).all():
        raise ValueError("binary mask required. Explicitly threshold intensities or labels first")
    return a.astype(bool, copy=False)


def labels(value):
    a = array(value)
    if a.dtype.kind not in "iu" or np.min(a) < 0:
        raise ValueError("expected nonnegative integer label IDs with background 0")
    return a
