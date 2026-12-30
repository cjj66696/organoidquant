"""Read one TIFF series. Avoid guessing time, channel or sample semantics."""
import numpy as np
import tifffile

from ._validate import array


def standardize_to_czyx(image, axes):
    """Permute unique axes, dropping only singleton extras and adding missing C or Z."""
    a = np.asarray(image)
    order = axes.upper()
    if (len(order) != a.ndim or len(set(order)) != a.ndim
            or not set("YX").issubset(order)):
        raise ValueError("axes must match rank, include Y and X, and have no duplicates")
    extras = tuple(i for i, key in enumerate(order) if key not in "CZYX")
    if any(a.shape[i] != 1 for i in extras):
        raise ValueError("select one time point or pass explicit axes for this series")
    a = np.squeeze(a, axis=extras)
    order = "".join(k for k in order if k in "CZYX")
    for key in "ZC":
        if key not in order:
            a = a[None]
            order = key + order
    return array(a.transpose([order.index(k) for k in "CZYX"]), 4)


def read_stack(path, *, axes=None, series=0):
    """Read a TIFF or OME-TIFF series into CZYX. Explicit axes override metadata."""
    with tifffile.TiffFile(path) as tif:
        stack = tif.series[series]
        return standardize_to_czyx(stack.asarray(), stack.axes if axes is None else axes)
