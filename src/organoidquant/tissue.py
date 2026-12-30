"""Transparent whole-tissue mask baseline for intensity stacks."""
import numpy as np
from scipy import ndimage as ndi

from . import _validate as check
from .preprocessing import percentile_normalize


def tissue_mask(image, *, channels=None, percentile=35, sigma=(0.5, 1.5, 1.5),
                min_voxels=1, largest=True, fill_xy=False):
    """Combine selected normalized channels by maximum and threshold positive signal."""
    stack = check.array(image, 4)
    selected = list(range(len(stack))) if channels is None else list(channels)
    if not selected or any(type(i) is not int or not 0 <= i < len(stack) for i in selected):
        raise ValueError("select at least one valid integer channel index")
    if not 0 <= percentile <= 100 or type(min_voxels) is not int or min_voxels < 1:
        raise ValueError("invalid percentile or minimum size")
    widths = np.asarray(sigma, float)
    if widths.shape != (3,) or (widths < 0).any() or not np.isfinite(widths).all():
        raise ValueError("sigma must contain three finite nonnegative widths in voxels")
    signal = np.maximum.reduce([percentile_normalize(stack[i]) for i in selected])
    smooth = ndi.gaussian_filter(signal, sigma=widths)
    positive = smooth[smooth > 0]
    if not positive.size:
        return np.zeros_like(signal, dtype=bool)
    m = smooth >= np.percentile(positive, percentile)
    if fill_xy:
        m = np.stack([ndi.binary_fill_holes(layer) for layer in m])
    ids, _ = ndi.label(m, structure=np.ones((3, 3, 3)))
    counts = np.bincount(ids.ravel())
    counts[0] = 0
    keep = counts >= min_voxels
    if largest and keep.any():
        return ids == np.argmax(counts)
    return keep[ids]
