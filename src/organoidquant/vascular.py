"""Weighted edge lengths on the 26-neighbour voxel graph."""
from itertools import product

import numpy as np
from scipy import ndimage as ndi

from . import _validate as check


def skeleton_length_um(skeleton, spacing):
    """Sum each undirected neighbour edge once, in physical coordinates."""
    sk = check.mask(skeleton)
    scale = check.spacing(spacing)
    total = 0.0
    for delta in product((-1, 0, 1), repeat=3):
        # The first nonzero component selects exactly one of d and -d.
        if delta <= (0, 0, 0):
            continue
        a = tuple(slice(max(0, -d), n - max(0, d)) for d, n in zip(delta, sk.shape))
        b = tuple(slice(max(0, d), n - max(0, -d)) for d, n in zip(delta, sk.shape))
        count = np.count_nonzero(sk[a] & sk[b])
        total += count * np.linalg.norm(scale * delta)
    return float(total)


def vessel_metrics(mask, skeleton, spacing):
    """Measure an input binary vessel mask and its supplied skeleton."""
    m, sk = check.mask(mask), check.mask(skeleton)
    if m.shape != sk.shape or (sk & ~m).any():
        raise ValueError("skeleton must match the mask shape and lie within it")
    scale = check.spacing(spacing)
    labels, n = ndi.label(m, structure=np.ones((3, 3, 3)))
    sizes = np.bincount(labels.ravel())[1:]
    return dict(volume_um3=float(m.sum() * scale.prod()), components=int(n),
                largest_fraction=float(sizes.max() / sizes.sum()) if n else 0.0,
                skeleton_length_um=skeleton_length_um(sk, scale),
                length_method="undirected_26_neighbor_edges")
