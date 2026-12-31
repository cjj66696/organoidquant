import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_array_equal

import organoidquant as oq


class Stub:
    def __init__(self):
        self.calls = []

    def eval(self, block, **kwargs):
        self.calls.append(kwargs)
        output = np.zeros(block.shape, np.int64)
        output[..., 2:4, 2:4] = 2000000000
        output.ravel()[0] = 9
        block[...] = 0
        return output, None, None


class SegmentationTests(unittest.TestCase):
    def setUp(self):
        self.a = np.ones((3, 8, 9))
        self.model = Stub()

    def test_3d(self):
        labels = oq.segment_nuclei(self.a, [3, .5, .5], model=self.model, min_size=3)
        self.assertEqual(labels.dtype, np.uint32)
        assert_array_equal(self.a, 1)
        self.assertEqual(labels.max(), 1)
        self.assertEqual(labels.sum(), 12)
        args = self.model.calls[0]
        self.assertEqual(args["anisotropy"], 6)
        self.assertEqual(args["z_axis"], 0)
        self.assertTrue(args["do_3D"])

    def test_slice_ids(self):
        labels = oq.segment_nuclei(self.a, [2, 1, 1], model=self.model, mode="slices", min_size=4)
        assert_array_equal(labels[:, 2, 2], [1, 2, 3])
        self.assertTrue(all(not args["do_3D"] for args in self.model.calls))
        self.assertEqual(labels[:, 0, 0].sum(), 0)

    def test_single_plane(self):
        labels = oq.segment_nuclei(self.a[:1], [1, 1, 1], model=self.model)
        self.assertEqual(labels.shape, (1, 8, 9))
        self.assertFalse(self.model.calls[0]["do_3D"])
        self.assertFalse(labels.any())

    def test_invalid(self):
        for opts in [dict(min_size=0), dict(diameter_px=np.nan), dict(mode="flat")]:
            with self.assertRaises(ValueError):
                oq.segment_nuclei(self.a, [2, 1, 1], model=self.model, **opts)
        with self.assertRaises(ValueError):
            oq.segment_nuclei(self.a, [2, 3, 1], model=self.model)
        self.assertFalse(self.model.calls)

    def test_reject_bad_results(self):
        for bad in [np.zeros((8, 9), int), -self.a.astype(int), self.a]:
            with patch.object(self.model, "eval", return_value=bad), self.assertRaises(ValueError):
                oq.segment_nuclei(self.a, [1, 1, 1], model=self.model)

    def test_backend_errors_propagate(self):
        with patch.object(self.model, "eval", side_effect=TypeError("bad backend")) as call:
            with self.assertRaisesRegex(TypeError, "bad backend"):
                oq.segment_nuclei(self.a, [1, 1, 1], model=self.model)
            call.assert_called_once()

    def test_optional_backend(self):
        with patch("organoidquant.segmentation.version", return_value="4.0"):
            with self.assertRaisesRegex(ImportError, "3.1.1.3"):
                oq.load_cellpose()
        with patch("organoidquant.segmentation.version", side_effect=ModuleNotFoundError):
            with self.assertRaisesRegex(ImportError, "cellpose extra"):
                oq.load_cellpose()
