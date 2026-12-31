import unittest

import numpy as np
from numpy.testing import assert_allclose

import organoidquant as oq


class SpatialTests(unittest.TestCase):
    def test_distances(self):
        labels = np.zeros((5, 7, 9), np.int64)
        labels[1, 3, 4] = 8
        labels[3, 3, 4] = 2000000000
        mask = np.ones_like(labels, bool)
        v = np.zeros_like(mask)
        v[:, :, 6] = True
        f = oq.spatial_features(labels, (2, 1, .5), vessels=v, tissue=mask)
        assert_allclose(f.nearest_um, [4, 4])
        assert_allclose(f.vessel_distance_um, [1, 1])
        assert_allclose(f.depth_um, [2.5, 2.5])
        assert_allclose(f.z_um, [2, 6])
        with self.assertRaises(ValueError):
            oq.spatial_features(labels, (2, 1, .5), vessels=v[1:])

    def test_absent(self):
        a = np.zeros((3, 3, 3), int)
        self.assertTrue(oq.spatial_features(a, [1]*3).empty)
        a[1, 1, 1] = 1
        f = oq.spatial_features(a, [1]*3, vessels=a == 2, tissue=a == 2)
        self.assertTrue(f[["nearest_um", "vessel_distance_um", "depth_um"]].isna().all().all())

    def test_by_group_and_coincident_points(self):
        p = [[0, 0, 0], [0, 0, 0], [3, 4, 0]]
        tags = ["A", "A", "B"]
        result = oq.nearest_by_type(p, tags)
        assert_allclose(result.A, [0, 0, 5])
        assert_allclose(result.B, [5, 5, np.nan])
        with self.assertRaises(ValueError):
            oq.nearest_by_type(p, tags[:2])

    def test_entropy(self):
        points = [[0, 0, 0], [0, 1, 1], [2, 1, 1]]
        r = oq.grid_entropy(points, ["A", "B", "A"], 2)
        assert_allclose(r.entropy_bits, [1, 0])
        assert_allclose(r["count"], [2, 1])

    def test_uncorrected(self):
        p = [[0, 0, 0], [0, 0, 2], [0, 0, 5]]
        r = oq.ripley_k_3d(p, [0, 2, 3, 5], volume_um3=600)
        assert_allclose(r.K_um3, [0, 200, 400, 600])
        assert_allclose(r.L_um**3, 3*r.K_um3/(4*np.pi))
        self.assertEqual(r.correction[0], "none")

    def test_translated_box(self):
        p = [[0, 0, 0], [0, 0, 2]]
        r = oq.ripley_k_3d(p, [1, 2], box_um=[10, 10, 10])
        assert_allclose(r.K_um3, [0, 1250])
        assert_allclose(oq.ripley_k_3d([p[0], p[0]], [0], box_um=[10]*3).K_um3, [1000])
        self.assertTrue(oq.ripley_k_3d(p[:1], [2], volume_um3=1).K_um3.isna().all())

    def test_invalid_box(self):
        p = [[0, 0, 0], [1, 1, 1]]
        for options in [dict(box_um=[1]*3), dict(box_um=[5]*3, volume_um3=1),
                        dict(volume_um3=0), dict(box_um=[2]*3), {}]:
            with self.assertRaises(ValueError):
                oq.ripley_k_3d(p, [2], **options)
        with self.assertRaises(ValueError):
            oq.ripley_k_3d(p, [3, 1], volume_um3=1)
