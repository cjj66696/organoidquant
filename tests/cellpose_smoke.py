"""Explicit optional integration check using cached weights and synthetic blobs."""
import numpy as np
from scipy import ndimage as ndi

from organoidquant.segmentation import load_cellpose, segment_nuclei


def main():
    model = load_cellpose()
    z, y, x = np.indices((17, 80, 80))
    centers = [(8, 22, 24), (8, 54, 56)]
    image = np.zeros(z.shape, np.float32)
    for k, j, i in centers:
        d2 = (2 * (z - k))**2 + (y - j)**2 + (x - i)**2
        image += ndi.gaussian_filter((d2 <= 9**2).astype(np.float32), (0.6, 1, 1))
    for mode in ("3d", "slices"):
        labels = segment_nuclei(image, (2, 1, 1), model=model, mode=mode, diameter_px=18)
        ids = [int(labels[pt]) for pt in centers]
        print(mode, "labels", labels.max(), "centre IDs", ids)
        if (labels.shape != image.shape or labels.dtype != np.uint32
                or min(ids) == 0 or len(set(ids)) != len(centers) or labels[0, 0, 0]):
            raise AssertionError("synthetic nuclei did not resolve into distinct foreground IDs")
        if mode == "3d" and any(labels[k - 1, j, i] != labels[k, j, i] for k, j, i in centers):
            raise AssertionError("3D labels must be continuous across central slices")


if __name__ == "__main__":
    main()
