"""A small, deterministic example. No downloads, files or learned models."""
import numpy as np
import organoidquant as oq


def example():
    z, y, x = np.indices((21, 41, 41))
    radius = np.sqrt((2 * (z - 10))**2 + (y - 20)**2 + (x - 20)**2)
    mask = radius <= 16
    signal = np.stack([np.maximum(16 - radius, 0), np.where(mask, radius, 0)])
    cells = np.zeros_like(z, dtype=np.int32)
    cells[(z - 10)**2 * 4 + (y - 20)**2 + (x - 14)**2 <= 16] = 1
    cells[(z - 10)**2 * 4 + (y - 20)**2 + (x - 26)**2 <= 25] = 2
    return signal, mask, cells


if __name__ == "__main__":
    stack, tissue, labels = example()
    step = (2, 1, 1)
    print(oq.cell_geometry(labels, step).to_string(index=False))
    print(oq.tissue_metrics(tissue, step))
    print(oq.radial_profile(stack, tissue, step, bins=4).to_string(index=False))
    print(oq.colocalization(stack, tissue, [5, 8]).to_string(index=False))
