"""Calibrated label measurements. Integer coordinates are voxel centres."""
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage.measure import regionprops

from . import _validate as check


_COLUMNS = ("cell_id", "volume_voxels", "volume_um3", "axis_long_um", "axis_middle_um",
            "axis_short_um", "long_short_ratio", "middle_short_ratio", "long_middle_ratio",
            "relative_thickness", "touch_z", "touch_xy")


def cell_geometry(labels, spacing):
    """One row per positive integer ID. Use a solid cuboid model for each voxel."""
    values = check.labels(labels)
    scale = check.spacing(spacing)
    # Compact IDs before regionprops to avoid allocating up to max(label).
    ids = np.unique(values)
    ids = ids[ids > 0]
    dense = np.zeros(values.shape, dtype=np.int32)
    fg = values > 0
    dense[fg] = np.searchsorted(ids, values[fg]) + 1
    rows = []
    for prop in regionprops(dense, spacing=tuple(scale), cache=False):
        inertia = prop.inertia_tensor
        covariance = np.eye(3) * np.trace(inertia) / 2 - inertia
        covariance += np.diag(scale ** 2 / 12)
        eigenvalues = np.linalg.eigvalsh(covariance)[::-1]
        a, b, c = np.sqrt(20 * np.maximum(eigenvalues, 0))
        voxels = int(prop.image.sum())
        edge = [sl.start == 0 or sl.stop == n for sl, n in zip(prop.slice, values.shape)]
        rows.append((int(ids[prop.label - 1]), voxels, voxels * scale.prod(),
                     a, b, c, a/c, b/c, a/b, c/np.sqrt(a*b), edge[0], any(edge[1:])))
    return pd.DataFrame.from_records(rows, columns=_COLUMNS)


def tissue_metrics(mask, spacing):
    """Whole-mask metrics. Projection holes describe XY geometry only."""
    m = check.mask(mask)
    vz, vy, vx = check.spacing(spacing)
    proj = m.any(axis=0)
    filled = ndi.binary_fill_holes(proj)
    holes = int(filled.sum() - proj.sum())
    nz = np.flatnonzero(m.any(axis=(1, 2)))
    volume = float(m.sum() * vz * vy * vx)
    # Physical coordinates are scaled before diagonalizing the projected covariance.
    xy = np.argwhere(proj) * (vy, vx)
    if len(xy):
        centered = xy - xy.mean(axis=0)
        mu = centered.T @ centered / len(xy)
        major, minor = 4 * np.sqrt(np.maximum(np.linalg.eigvalsh(mu)[::-1], 0))
    else:
        major = minor = 0.0
    return dict(tissue_volume_voxels=int(m.sum()), tissue_volume_um3=volume,
                projection_area_um2=float(proj.sum() * vy * vx),
                z_thickness_um=float((nz[-1] - nz[0] + 1) * vz) if nz.size else 0.0,
                xy_major_axis_um=float(major), xy_minor_axis_um=float(minor),
                xy_hole_area_um2=float(holes * vx * vy),
                xy_hole_fraction=float(holes / filled.sum()) if filled.any() else 0.0,
                equivalent_sphere_diameter_um=float((6 * volume / np.pi) ** (1 / 3)))
