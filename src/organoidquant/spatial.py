"""Per-label spatial measurements and 3D point-pattern summaries."""
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from . import _validate as check


def _points(points_um):
    a = np.asarray(points_um, dtype=float)
    if a.ndim != 2 or a.shape[1] != 3 or not np.isfinite(a).all():
        raise ValueError("expected an N by 3 array of finite physical ZYX coordinates")
    return a


def _groups(groups, n):
    kinds = np.asarray(groups, dtype=object)
    if kinds.shape != (n,) or pd.isna(kinds).any():
        raise ValueError("one nonmissing group per point required")
    return kinds


def spatial_features(labels, spacing, *, tissue=None, vessels=None):
    """Compute calibrated centroids, nearest neighbours, tissue depth and vessel distances."""
    a = check.labels(labels)
    scale = check.spacing(spacing)
    fg = np.nonzero(a)
    ids, inverse, counts = np.unique(a[fg], return_inverse=True, return_counts=True)
    pixels = np.column_stack([np.bincount(inverse, weights=v) / counts for v in fg])
    points = pixels * scale
    out = pd.DataFrame(points, columns=["z_um", "y_um", "x_um"])
    out.insert(0, "cell_id", ids)
    out["nearest_um"] = (cKDTree(points).query(points, k=2)[0][:, 1]
                         if len(points) > 1 else np.nan)
    indices = tuple(np.rint(pixels).astype(int).T)
    out["depth_um"] = np.nan
    out["vessel_distance_um"] = np.nan
    if tissue is not None:
        mask = check.mask(tissue)
        if mask.shape != a.shape:
            raise ValueError("tissue must match labels")
        depth = ndi.distance_transform_edt(np.pad(mask, 1), sampling=scale)[1:-1, 1:-1, 1:-1]
        out["depth_um"] = np.where(mask[indices], depth[indices], np.nan)
    if vessels is not None:
        mask = check.mask(vessels)
        if mask.shape != a.shape:
            raise ValueError("vessels must match labels")
        if mask.any():
            distance = ndi.distance_transform_edt(~mask, sampling=scale)
            out["vessel_distance_um"] = distance[indices]
    return out


def nearest_by_type(points_um, groups):
    """Return one distance column per target group, excluding only the same row."""
    pts = _points(points_um)
    tags = _groups(groups, len(pts))
    result = {}
    for group in pd.unique(tags):
        selected = np.flatnonzero(tags == group)
        distances, index = cKDTree(pts[selected]).query(pts, k=2)
        nearest = np.where(selected[index[:, 0]] == np.arange(len(pts)),
                           distances[:, 1], distances[:, 0])
        result[group] = np.where(np.isfinite(nearest), nearest, np.nan)
    return pd.DataFrame(result, index=np.arange(len(pts)))


def grid_entropy(points_um, groups, width_um):
    """Shannon entropy in bits within each occupied cube of a zero-anchored grid."""
    pts = _points(points_um)
    tags = _groups(groups, len(pts))
    if not np.isfinite(width_um) or width_um <= 0:
        raise ValueError("width_um must be positive and finite")
    cells = np.floor(pts / width_um).astype(np.int64)
    table = pd.DataFrame(cells, columns=["iz", "iy", "ix"])
    table["group"] = tags
    rows = []
    for key, frame in table.groupby(["iz", "iy", "ix"]):
        p = frame["group"].value_counts(normalize=True).to_numpy()
        rows.append((*key, len(frame), float(-(p * np.log2(p)).sum())))
    return pd.DataFrame(rows, columns=["iz", "iy", "ix", "count", "entropy_bits"])


def ripley_k_3d(points_um, radii_um, *, volume_um3=None, box_um=None):
    """Estimate 3D K and L. Pass volume alone, or box side lengths for translation correction."""
    pts = _points(points_um)
    r = np.asarray(radii_um, dtype=float)
    if (r.ndim != 1 or not r.size or not np.isfinite(r).all()
            or (r < 0).any() or (np.diff(r) <= 0).any()):
        raise ValueError("radii must be finite, nonnegative and strictly increasing")
    if (volume_um3 is None) == (box_um is None):
        raise ValueError("supply exactly one of volume_um3 or box_um")
    if box_um is not None:
        sides = check.spacing(box_um)
        if (pts < 0).any() or (pts >= sides).any():
            raise ValueError("box coordinates must be in [0, side) along each axis")
        if r[-1] >= sides.min():
            raise ValueError("translation correction requires radii below the shortest side")
        volume_um3 = float(sides.prod())
    if not np.isfinite(volume_um3) or volume_um3 <= 0:
        raise ValueError("volume_um3 must be positive and finite")
    n = len(pts)
    k = np.full(r.shape, np.nan)
    if n >= 2:
        tree = cKDTree(pts)
        if box_um is None:
            count = tree.count_neighbors(tree, r) - n
        else:
            # Accumulate unordered pairs by their first eligible radius, then double.
            hist = np.zeros_like(r)
            for i, p in enumerate(pts):
                j = np.asarray(tree.query_ball_point(p, r[-1]), dtype=int)
                delta = np.abs(pts[j[j > i]] - p)
                weights = 1 / np.prod(1 - delta / sides, axis=1)
                bins = np.searchsorted(r, np.linalg.norm(delta, axis=1))
                hist += np.bincount(bins, weights=weights, minlength=len(r))[:len(r)]
            count = 2 * np.cumsum(hist)
        k = count * (volume_um3 / (n * (n - 1)))
    length = np.cbrt(3 * k / (4 * np.pi))
    return pd.DataFrame(dict(radius_um=r, K_um3=k, L_um=length, L_minus_r_um=length - r,
                             correction="none" if box_um is None else "translation"))
