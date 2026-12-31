"""Synthetic tube and two labeled objects. No data or weights are read."""
import numpy as np

import organoidquant as oq


def main():
    step = (2, 1, 1)
    z, y, x = np.indices((15, 31, 40))
    tube = np.exp(-((z - 7)**2 * 4 + (y - 15)**2) / 8)
    result = oq.reconstruct_vessels(tube, step, sigmas_um=[1, 2])
    vertices, faces = oq.surface_mesh(result["mask"], step)
    print("Mesh", len(vertices), "vertices and", len(faces), "triangles")
    print("Network", result["metrics"])

    labels = np.zeros(tube.shape, np.uint16)
    labels[6:9, 6:9, 9:12] = 1
    labels[6:9, 21:24, 27:30] = 2
    table = oq.spatial_features(labels, step, vessels=result["mask"])
    print(table.to_string(index=False))
    pts = table[["z_um", "y_um", "x_um"]].to_numpy()
    np.testing.assert_allclose(table.nearest_um, np.hypot(15, 18))
    print(oq.nearest_by_type(pts, ["left", "right"]))
    print(oq.grid_entropy(pts, ["left", "right"], width_um=40))
    print(oq.ripley_k_3d(pts, [5, 10, 25], box_um=np.asarray(tube.shape) * step))


if __name__ == "__main__":
    main()
