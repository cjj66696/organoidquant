"""Analytic phantoms and an independent pair-enumeration reference."""
from itertools import combinations, permutations, product
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

import organoidquant as oq


class SkeletonTests(unittest.TestCase):
    def test_equal_lines(self):
        for axis in range(3):
            m = np.zeros((7, 7, 7), bool)
            index = [3, 3, 3]
            index[axis] = slice(1, 6)
            m[tuple(index)] = True
            self.assertEqual(oq.skeleton_length_um(m, (1, 1, 1)), 4)
            self.assertAlmostEqual(oq.skeleton_length_um(m, (2, .65, .65)),
                                   (8, 2.6, 2.6)[axis])

    def test_every_direction(self):
        step = np.array([3, 2, .75])
        for delta in product((-1, 0, 1), repeat=3):
            m = np.zeros((3, 3, 3), bool)
            m[1, 1, 1] = True
            m[tuple(np.array(delta) + 1)] = True
            self.assertAlmostEqual(oq.skeleton_length_um(m, step), np.linalg.norm(delta * step))

    def test_against_independent_reference(self):
        rng = np.random.default_rng(33)
        step = np.array([2.7, 1.1, .43])
        for shape in [(1, 5, 7), (5, 3, 1), (6, 4, 3), (1, 1, 1)]:
            for _ in range(8):
                m = rng.random(shape) < .35
                edges = combinations(np.argwhere(m), 2)
                reference = sum(np.linalg.norm((a - b) * step)
                                for a, b in edges if np.max(abs(a - b)) == 1)
                self.assertAlmostEqual(oq.skeleton_length_um(m, step), reference)

    def test_vessel(self):
        m = np.zeros((1, 2, 5), bool)
        m[0, 0, [0, 1, 4]] = True
        row = oq.vessel_metrics(m, m, [3, 2, .5])
        self.assertEqual(row["components"], 2)
        self.assertEqual(row["volume_um3"], 9)
        self.assertEqual(row["largest_fraction"], 2 / 3)
        self.assertEqual(row["skeleton_length_um"], .5)
        with self.assertRaises(ValueError):
            oq.vessel_metrics(m, ~m, [1, 1, 1])


class GeometryTests(unittest.TestCase):
    def test_cuboid_and_permutations(self):
        a = np.zeros((6, 7, 8), np.int64)
        a[1:3, 2:5, 2:7] = 2000000000
        for perm in permutations(range(3)):
            table = oq.cell_geometry(a.transpose(perm), np.array([4, 1, .25])[list(perm)])
            r = table.iloc[0]
            self.assertEqual(r.cell_id, 2000000000)
            self.assertEqual(r.volume_um3, 30)
            self.assertFalse(r.touch_z or r.touch_xy)
            assert_allclose([r.axis_long_um, r.axis_middle_um, r.axis_short_um],
                            np.sqrt(5 / 3) * np.array([8, 3, 1.25]))
            self.assertAlmostEqual(r.long_short_ratio, 8/1.25)

    def test_single_voxel_and_borders(self):
        a = np.zeros((5, 4, 6), np.int32)
        a[0, 2, 2] = 9
        a[3, 0, 2] = 1
        r = oq.cell_geometry(a, [2, 1, .5])
        self.assertEqual(r.cell_id.tolist(), [1, 9])
        self.assertEqual(r.touch_z.tolist(), [False, True])
        self.assertEqual(r.touch_xy.tolist(), [True, False])
        assert_allclose(r.axis_short_um, .5 * np.sqrt(5 / 3))
        assert_allclose(r.relative_thickness, .5 / np.sqrt(2))

    def test_irregular_labels_against_direct_point_covariance(self):
        rng = np.random.default_rng(12)
        step = np.array([1.8, .42, .57])
        for _ in range(10):
            labels = rng.integers(0, 4, (6, 7, 9))
            rows = oq.cell_geometry(labels, step)
            for row in rows.itertuples(index=False):
                coords = np.argwhere(labels == row.cell_id) * step
                cov = np.cov(coords.T, bias=True) + np.diag(step ** 2 / 12)
                expected = np.sqrt(20 * np.linalg.eigvalsh(cov)[::-1])
                assert_allclose([row.axis_long_um, row.axis_middle_um, row.axis_short_um],
                                expected, rtol=1e-10)
                self.assertAlmostEqual(row.volume_um3, len(coords) * step.prod())

    def test_empty_schema(self):
        a = np.zeros((2, 3, 4), int)
        b = np.ones_like(a)
        self.assertEqual(oq.cell_geometry(a, (1, 1, 1)).columns.tolist(),
                         oq.cell_geometry(b, (1, 1, 1)).columns.tolist())
        empty = oq.tissue_metrics(a, [1, 2, 3])
        self.assertEqual(empty.keys(), oq.tissue_metrics(b, [1, 2, 3]).keys())
        self.assertFalse(any(empty.values()))

    def test_hole_and_physical_axes(self):
        m = np.ones((3, 5, 5), bool)
        m[:, 2, 2] = False
        r = oq.tissue_metrics(m, [2, 1, .25])
        self.assertEqual(r["tissue_volume_um3"], 36)
        self.assertEqual(r["projection_area_um2"], 6)
        self.assertEqual(r["xy_hole_area_um2"], .25)
        self.assertAlmostEqual(r["xy_major_axis_um"] / r["xy_minor_axis_um"], 4)

    def test_bad_inputs(self):
        a = np.ones((3, 3, 3), int)
        for s in [(0, 1, 1), (-1, 1, 1), (1, 1), (1, 1, np.nan), (np.inf, 1, 1)]:
            with self.assertRaises(ValueError):
                oq.cell_geometry(a, s)
        for labels in [-a, a.astype(float), a[0], a[0:0]]:
            with self.assertRaises(ValueError):
                oq.cell_geometry(labels, [1, 1, 1])
        with self.assertRaises(ValueError):
            oq.tissue_metrics(a * 2, [1, 1, 1])


class SignalTests(unittest.TestCase):
    def test_constant_and_nonfinite(self):
        a = np.ones((4, 4, 4))
        assert_array_equal(oq.preprocess_channel(a), 0)
        a[1] = np.nan
        with self.assertRaises(ValueError):
            oq.percentile_normalize(a)

    def test_preprocess(self):
        a = np.random.default_rng(51).random((6, 12, 24))
        old = a.copy()
        output = oq.preprocess_channel(a)
        self.assertTrue(np.isfinite(output).all())
        self.assertTrue(output.min() == 0 and output.max() == 1)
        assert_array_equal(a, old)

    def test_select_tissue(self):
        a = np.zeros((2, 4, 12, 12))
        a[1, :, 2:6, 2:6] = 7
        a[1, 1, 10, 10] = 7
        self.assertFalse(oq.tissue_mask(a, channels=[0]).any())
        self.assertEqual(oq.tissue_mask(a, channels=[1], sigma=(0, 0, 0)).sum(), 64)
        with self.assertRaises(ValueError):
            oq.tissue_mask(a, channels=[2])

    def test_profile(self):
        m = np.ones((7, 7, 7), bool)
        labels = oq.radial_bins(m, [1, 1, 1], 5)
        self.assertEqual(labels[3, 3, 3], 5)
        assert_array_equal(labels, labels[::-1, :, ::-1])
        r = oq.radial_profile(np.stack([m, m * 5]), m, [2, 1, .5], bins=8)
        self.assertEqual(len(r), 16)
        assert_allclose(r.groupby("channel").volume_um3.sum(), [343, 343])
        assert_allclose(r[r.channel == 1]["mean"].dropna(), 5)
        self.assertTrue(r[r.voxels == 0]["mean"].isna().all())
        with self.assertRaises(ValueError):
            oq.radial_bins(m, [1, 1, 1], 0)

    def test_empty_profile(self):
        a = np.zeros((3, 4, 5))
        frame = oq.radial_profile(a[None], a, [1, 1, 1], bins=300)
        self.assertEqual(len(frame), 300)
        self.assertTrue(frame["mean"].isna().all())
        with self.assertRaises(ValueError):
            oq.radial_profile(a[None], a[:, :, :-1], [1, 1, 1])

    def test_overlap(self):
        a = np.arange(8).reshape(2, 2, 2)
        t = oq.colocalization(np.stack([a, 7-a, a*0]), a >= 0, [2, 2, 0])
        self.assertAlmostEqual(t.pearson[0], -1)
        self.assertEqual(t.jaccard[0], .25)
        self.assertTrue(np.isnan(t.pearson[1]))
