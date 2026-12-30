"""Preprocessing utilities for 3D fluorescence channels."""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from ._validate import array


def as_float32(img: np.ndarray) -> np.ndarray:
    return array(img).astype(np.float32, copy=False)


def percentile_normalize(img: np.ndarray, p_low: float = 1, p_high: float = 99.5, eps: float = 1e-6) -> np.ndarray:
    """Normalize one 3D channel to 0-1 by percentiles."""
    img = as_float32(img)
    if not 0 <= p_low < p_high <= 100 or not eps > 0:
        raise ValueError("invalid percentile range or epsilon")
    lo, hi = np.percentile(img, [p_low, p_high])
    if hi - lo < eps:
        return np.zeros_like(img, dtype=np.float32)
    out = (img - lo) / (hi - lo)
    return np.clip(out, 0, 1).astype(np.float32)


def subtract_background_3d(img: np.ndarray, sigma: tuple[float, float, float] = (1, 15, 15)) -> np.ndarray:
    """Estimate smooth background by Gaussian filter and subtract."""
    img = as_float32(img)
    if np.any(np.asarray(sigma) < 0) or not np.isfinite(sigma).all():
        raise ValueError("invalid sigma")
    background = ndi.gaussian_filter(img, sigma=sigma)
    corrected = img - background
    corrected[corrected < 0] = 0
    return corrected.astype(np.float32)


def correct_z_attenuation(img: np.ndarray, q: float = 95, sigma: float = 2, eps: float = 1e-6) -> np.ndarray:
    """Correct z-dependent intensity decay using a smoothed per-z high-percentile profile."""
    img = as_float32(img)
    if not (0 <= q <= 100 and sigma > 0 and eps > 0):
        raise ValueError("invalid correction parameters")
    if img.shape[0] <= 1:
        return img
    profile = np.percentile(img.reshape(img.shape[0], -1), q, axis=1)
    profile = ndi.gaussian_filter1d(profile.astype(np.float32), sigma=sigma, mode="nearest")
    target = np.nanmedian(profile[profile > eps]) if np.any(profile > eps) else 1.0
    factors = target / np.maximum(profile, eps)
    corrected = img * factors[:, None, None]
    return corrected.astype(np.float32)


def preprocess_channel(
    img: np.ndarray,
    bg_sigma: tuple[float, float, float] = (1, 15, 15),
    p_low: float = 1,
    p_high: float = 99.5,
    do_z_correction: bool = True,
    denoise_sigma: tuple[float, float, float] = (0.5, 0.8, 0.8),
) -> np.ndarray:
    """Run robust default preprocessing for one 3D channel."""
    out = subtract_background_3d(img, sigma=bg_sigma)
    out = percentile_normalize(out, p_low=p_low, p_high=p_high)
    if do_z_correction:
        out = correct_z_attenuation(out)
        out = percentile_normalize(out, p_low=p_low, p_high=p_high)
    if np.any(np.asarray(denoise_sigma) < 0) or not np.isfinite(denoise_sigma).all():
        raise ValueError("invalid denoising sigma")
    if any(v > 0 for v in denoise_sigma):
        out = ndi.gaussian_filter(out, sigma=denoise_sigma)
    return percentile_normalize(out, p_low=p_low, p_high=p_high)
