"""Optional Cellpose 3 integration. No backend imports at package import time."""
from importlib.metadata import version
from numbers import Integral
from pathlib import Path

import numpy as np

from . import _validate as check


def load_cellpose(*, weights=None, gpu=False, allow_download=False):
    """Load the classic nuclei model, or a trusted local Cellpose 3 weights file."""
    if type(gpu) is not bool or type(allow_download) is not bool:
        raise ValueError("gpu and allow_download must be booleans")
    path = None if weights is None else Path(weights).expanduser().resolve(strict=True)
    if path is not None and not path.is_file():
        raise ValueError("weights must point to a local file")
    try:
        installed = version("cellpose")
    except ModuleNotFoundError as exc:
        raise ImportError("Install the optional cellpose extra to load a model") from exc
    if installed != "3.1.1.3":
        raise ImportError("The optional adapter requires cellpose==3.1.1.3")
    from cellpose import models

    if path is None and not allow_download:
        path = models.MODEL_DIR / "nucleitorch_0"
        if not path.is_file():
            raise FileNotFoundError("No cached nuclei weights. Supply weights or opt into download.")
    if path is not None:
        return models.CellposeModel(gpu=gpu, pretrained_model=str(path.resolve()))
    return models.CellposeModel(gpu=gpu, model_type="nuclei")


def _compact(values, shape, minimum):
    a = np.asarray(values)
    if a.shape != shape or a.dtype.kind not in "iu" or a.min() < 0:
        raise ValueError("Cellpose must return nonnegative integer labels matching the input")
    ids, inverse, counts = np.unique(a.ravel(), return_inverse=True, return_counts=True)
    keep = (ids > 0) & (counts >= minimum)
    remap = np.where(keep, np.cumsum(keep), 0)
    return remap[inverse].reshape(shape).astype(np.uint32)


def segment_nuclei(image, spacing, *, model=None, mode="3d", diameter_px=None,
                   min_size=20, flow_threshold=0.4, cellprob_threshold=0.0):
    """Label one ZYX channel with Cellpose. Slice mode never joins labels across Z."""
    a = check.array(image)
    sz, sy, sx = check.spacing(spacing)
    if not np.isclose(sy, sx, rtol=1e-5, atol=0):
        raise ValueError("Cellpose requires equal XY spacing. Resample before segmentation.")
    if mode not in ("3d", "slices"):
        raise ValueError("mode must be '3d' or 'slices'")
    if isinstance(min_size, bool) or not isinstance(min_size, Integral) or min_size < 1:
        raise ValueError("min_size must be a positive voxel count")
    if diameter_px is not None and not (np.isfinite(diameter_px) and diameter_px > 0):
        raise ValueError("diameter_px must be positive")
    if not np.isfinite([flow_threshold, cellprob_threshold]).all() or flow_threshold < 0:
        raise ValueError("invalid segmentation thresholds")
    if model is None:
        model = load_cellpose()

    def infer(block, **options):
        result = model.eval(block.astype(np.float32, copy=True), channels=[0, 0],
                            channel_axis=None, diameter=diameter_px, min_size=int(min_size),
                            cellprob_threshold=cellprob_threshold,
                            flow_threshold=flow_threshold, **options)
        masks = result[0] if isinstance(result, tuple) else result
        return _compact(masks, block.shape, min_size)

    if mode == "3d" and a.shape[0] > 1:
        return infer(a, do_3D=True, z_axis=0, anisotropy=float(sz / sx))
    labels = np.zeros(a.shape, dtype=np.uint32)
    offset = 0
    for z, plane in enumerate(a):
        local = infer(plane, do_3D=False)
        n = int(local.max())
        if offset + n > np.iinfo(np.uint32).max:
            raise OverflowError("too many objects for uint32 labels")
        local[local > 0] += offset
        labels[z] = local
        offset += n
    return labels
