"""Vessel segmentation, physical surface extraction and exclusive OBJ export."""
from numbers import Integral
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.filters import frangi
from skimage.measure import marching_cubes
from skimage.morphology import skeletonize

from . import _validate as check
from .vascular import vessel_metrics


def _resize(values, scale, shape):
    # Preserve the centre of voxel (0, 0, 0) in both coordinate systems.
    return ndi.affine_transform(values, np.diag(scale), output_shape=shape,
                                order=1, mode="nearest", prefilter=False)


def reconstruct_vessels(image, spacing, *, sigmas_um, percentiles=(95, 99),
                        min_voxels=1, grid_um=None, max_grid_voxels=32_000_000):
    """Enhance bright tubes in a ZYX channel and return native-grid masks and metrics."""
    a = check.array(image)
    step = check.spacing(spacing)
    scales = np.asarray(sigmas_um, dtype=float)
    if (scales.ndim != 1 or not scales.size or not np.isfinite(scales).all()
            or np.any(scales <= 0)):
        raise ValueError("provide one or more positive finite Frangi scales in micrometres")
    low, high = percentiles
    if not 0 <= low <= high <= 100:
        raise ValueError("percentiles must satisfy 0 <= low <= high <= 100")
    for size in (min_voxels, max_grid_voxels):
        if isinstance(size, bool) or not isinstance(size, Integral) or size < 1:
            raise ValueError("size limits must be positive integers")
    grid = float(step.min() if grid_um is None else grid_um)
    if grid <= 0 or not np.isfinite(grid) or min(a.shape) < 2:
        raise ValueError("provide a positive grid_um and at least two voxels per axis")
    dims = np.ceil((np.asarray(a.shape) - 1) * step / grid) + 1
    if not np.isfinite(dims).all() or dims.prod() > max_grid_voxels:
        raise ValueError("isotropic grid too large. Crop the stack or increase grid_um.")
    shape = tuple(dims.astype(int))
    response = np.zeros(a.shape, dtype=np.float32)
    if a.max() != a.min():
        values = a.astype(np.float32)
        values -= values.min()
        values /= values.max()
        resize = not np.all(step == grid)
        work = _resize(values, grid / step, shape) if resize else values
        signal = frangi(work, sigmas=np.sort(scales / grid), black_ridges=False)
        response = _resize(signal, step / grid, a.shape) if resize else signal
        if not np.isfinite(response).all():
            raise ValueError("nonfinite vessel response. Check input range and scales.")
    positive = response[response > 0]
    conn = np.ones((3, 3, 3), bool)
    mask = np.zeros(a.shape, bool)
    lo = hi = 0.0
    if positive.size:
        lo, hi = np.percentile(positive, [low, high])
        mask = ndi.binary_propagation(response >= hi, structure=conn, mask=response >= lo)
        ids, _ = ndi.label(mask, structure=conn)
        counts = np.bincount(ids.ravel())
        counts[0] = 0
        mask = counts[ids] >= min_voxels
    skeleton = skeletonize(mask).astype(bool)
    return dict(mask=mask, skeleton=skeleton, vesselness=response, grid_um=grid,
                thresholds=(float(lo), float(hi)),
                metrics=vessel_metrics(mask, skeleton, step))


def surface_mesh(mask, spacing):
    """Return XYZ vertices in micrometres and zero-based triangle indices."""
    m = check.mask(mask)
    step = check.spacing(spacing)
    if not m.any():
        raise ValueError("an empty mask has no surface")
    vertices, faces, _, _ = marching_cubes(
        np.pad(m, 1).astype(np.float32), level=0.5, allow_degenerate=False)
    xyz = np.ascontiguousarray(((vertices.astype(float) - 1) * step)[:, ::-1])
    # Marching cubes returns descending winding in ZYX. Keep outward normals in XYZ.
    return xyz, np.ascontiguousarray(faces)


def write_obj(path, mask, spacing):
    """Write a new OBJ file with XYZ coordinates and one-based faces."""
    path = Path(path)
    if path.suffix.lower() != ".obj":
        raise ValueError("choose a new .obj path")
    vertices, faces = surface_mesh(mask, spacing)
    with path.open("x", encoding="ascii", newline="\n") as stream:
        stream.write("# OrganoidQuant XYZ, micrometres\n")
        np.savetxt(stream, vertices, fmt="v %.12g %.12g %.12g")
        np.savetxt(stream, faces + 1, fmt="f %d %d %d")
