"""Pairwise intensity correlations and thresholded overlap inside a shared mask."""
from itertools import combinations

import numpy as np
import pandas as pd

from . import _validate as check


def colocalization(image, mask, thresholds):
    """Use original signal units, strict greater-than thresholds and pairwise Jaccard."""
    stack, roi = check.array(image, 4), check.mask(mask)
    levels = np.asarray(thresholds, float)
    if stack.shape[1:] != roi.shape or len(stack) < 2:
        raise ValueError("provide matching images with at least two channels")
    if levels.shape != (len(stack),) or not np.isfinite(levels).all():
        raise ValueError("one finite threshold per channel is required")
    rows = []
    for i, j in combinations(range(len(stack)), 2):
        a, b = stack[i][roi].astype(float), stack[j][roi].astype(float)
        ap, bp = a > levels[i], b > levels[j]
        shared, union = np.count_nonzero(ap & bp), np.count_nonzero(ap | bp)
        valid = len(a) > 1 and np.ptp(a) > 0 and np.ptp(b) > 0
        rows.append(dict(channel_a=i, channel_b=j, roi_voxels=len(a),
                         pearson=float(np.corrcoef(a, b)[0, 1]) if valid else np.nan,
                         overlap_voxels=shared, jaccard=shared / union if union else np.nan))
    return pd.DataFrame(rows)
