"""Channel profiles by normalized distance to the nearest background voxel."""
from numbers import Integral

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

from . import _validate as check
from .preprocessing import percentile_normalize


def radial_bins(mask, spacing, bins=6):
    """Return 0 outside the mask and 1..bins from edge to deepest interior."""
    tissue = check.mask(mask)
    step = check.spacing(spacing)
    if isinstance(bins, bool) or not isinstance(bins, Integral) or not 1 <= bins <= 65535:
        raise ValueError("bins must be an integer in [1, 65535]")
    result = np.zeros(tissue.shape, dtype=np.uint16)
    if tissue.any():
        dist = ndi.distance_transform_edt(np.pad(tissue, 1), sampling=step)[1:-1, 1:-1, 1:-1]
        depths = dist[tissue] / dist.max()
        result[tissue] = np.minimum(np.floor(depths * bins) + 1, bins)
    return result


def radial_profile(image, mask, spacing, *, bins=6, normalize=False):
    """Return a tidy table with one row per channel per bin, preserving empty bins."""
    stack = check.array(image, 4)
    levels = radial_bins(mask, spacing, bins)
    if stack.shape[1:] != levels.shape:
        raise ValueError("CZYX image and ZYX tissue mask must have matching spatial shape")
    v = check.spacing(spacing).prod()
    counts = np.bincount(levels.ravel(), minlength=bins + 1)
    rows = []
    flat = levels.ravel()
    order = np.argsort(flat, kind="stable")
    stops = np.cumsum(counts)
    for ch, channel in enumerate(stack):
        signal = percentile_normalize(channel) if normalize else channel
        values = signal.ravel()[order]
        for i in range(1, bins + 1):
            region = values[stops[i - 1]:stops[i]]
            rows.append(dict(channel=ch, radial_bin=i, voxels=int(counts[i]),
                             volume_um3=counts[i] * v, normalized=bool(normalize),
                             mean=float(region.mean(dtype=float)) if region.size else np.nan,
                             p90=float(np.percentile(region, 90)) if region.size else np.nan))
    return pd.DataFrame(rows)
