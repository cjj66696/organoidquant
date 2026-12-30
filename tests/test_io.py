from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd
import tifffile

import organoidquant as oq
from organoidquant.cli import main


class IOTests(unittest.TestCase):
    def test_axes(self):
        a = np.arange(120).reshape(2, 3, 4, 5)
        b = oq.standardize_to_czyx(a.transpose(1, 0, 3, 2)[None], "TZCXY")
        np.testing.assert_array_equal(a, b)
        self.assertEqual(oq.standardize_to_czyx(a[0, 0], "YX").shape, (1, 1, 4, 5))
        for order in ["TCYX", "XXYZ", "CZA", "ZCYT"]:
            with self.assertRaises(ValueError):
                oq.standardize_to_czyx(a, order)

    def test_ome(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "demo.ome.tif"
            a = np.arange(240, dtype=np.uint16).reshape(2, 3, 5, 8)
            tifffile.imwrite(path, a, photometric="minisblack", metadata={"axes": "ZCYX"})
            np.testing.assert_array_equal(oq.read_stack(path), a.swapaxes(0, 1))

    def test_cli_exclusive(self):
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()), redirect_stderr(StringIO()):
            path = Path(tmp) / "labels.tif"
            table = Path(tmp) / "test.csv"
            a = np.zeros((4, 8, 9), np.uint16)
            a[1:3, 2:6, 1:5] = 1
            tifffile.imwrite(path, a, photometric="minisblack", metadata={"axes": "ZYX"})
            args = [str(path), str(table), "--spacing", "2", "1", "1"]
            self.assertEqual(main(args), 0)
            self.assertEqual(pd.read_csv(table).volume_um3[0], 64)
            old = table.read_bytes()
            self.assertEqual(main(args), 2)
            self.assertEqual(old, table.read_bytes())
