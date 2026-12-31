from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

import organoidquant as oq


class ReconstructionTests(unittest.TestCase):
    def test_tube(self):
        z, y, _ = np.indices((15, 31, 40))
        data = np.exp(-((z-7)**2 * 4 + (y-15)**2) / 8)
        original = data.copy()
        result = oq.reconstruct_vessels(data, (2, 1, 1), sigmas_um=[1, 2], min_voxels=10)
        assert_array_equal(data, original)
        mask, sk = result["mask"], result["skeleton"]
        self.assertEqual(mask.shape, data.shape)
        self.assertTrue(mask[7, 15].all())
        self.assertFalse(mask[:, 0].any())
        self.assertTrue(sk.any())
        self.assertFalse((sk & ~mask).any())
        self.assertGreater(result["metrics"]["skeleton_length_um"], 30)
        self.assertEqual(result["metrics"]["volume_um3"], mask.sum() * 2)

    def test_remove_small(self):
        a = np.zeros((10, 10, 10))
        a[:, 5, 5] = 1
        r = oq.reconstruct_vessels(a, [1]*3, sigmas_um=[1], min_voxels=1001)
        self.assertFalse(r["mask"].any())

    def test_constant_and_empty(self):
        a = np.ones((5, 6, 7))
        result = oq.reconstruct_vessels(a, [1]*3, sigmas_um=[1])
        self.assertFalse(result["mask"].any())
        self.assertEqual(result["metrics"]["components"], 0)
        with self.assertRaises(ValueError):
            oq.surface_mesh(result["mask"], [1]*3)

    def test_limits(self):
        for options in [dict(sigmas_um=[]), dict(sigmas_um=[0]), dict(sigmas_um=[1], grid_um=0),
                        dict(sigmas_um=[1], percentiles=(90, 30)),
                        dict(sigmas_um=[1], max_grid_voxels=50)]:
            with self.assertRaises(ValueError):
                oq.reconstruct_vessels(np.ones((4, 4, 4)), [3, 1, 1], **options)

    def test_closed_surface_orientation(self):
        a = np.ones((2, 3, 4))
        vertices, faces = oq.surface_mesh(a, (2, 1, .5))
        assert_allclose(vertices.min(0), [-.25, -.5, -1])
        assert_allclose(vertices.max(0), [1.75, 2.5, 3])
        p, q, r = vertices[faces.T]
        self.assertGreater(np.sum(p * np.cross(q, r)), 0)
        edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
        counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)[1]
        assert_array_equal(counts, 2)

    def test_export(self):
        with TemporaryDirectory() as tmp:
            a = np.zeros((3, 3, 3))
            a[1, 1, 1] = 1
            path = Path(tmp) / "sample.obj"
            oq.write_obj(path, a, (1, 2, 3))
            lines = path.read_text().splitlines()
            self.assertEqual(sum(line.startswith("v ") for line in lines), 6)
            idx = [int(v) for line in lines if line.startswith("f ") for v in line.split()[1:]]
            self.assertEqual((min(idx), max(idx)), (1, 6))
            with self.assertRaises(FileExistsError):
                oq.write_obj(path, a, (1, 2, 3))
