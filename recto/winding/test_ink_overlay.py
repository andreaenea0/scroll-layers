"""Confirm alignment, sparse storage and label separation at a non-chunk origin."""

import tempfile
import unittest
from pathlib import Path

import numpy as np
import zarr

from recto.winding.ink_overlay import view, write_overlay


class TestOverlay(unittest.TestCase):
    def test_native(self):
        shape = (23000, 6755, 6755)
        start = np.array([17303, 2001, 2309])
        score = np.zeros((256, 256, 256), "f4")
        score[10, 12, 43] = 1.0
        score[1, 2, 3] = 0.5
        with tempfile.TemporaryDirectory() as root:
            out = Path(root) / "ink.zarr"
            write_overlay(out, score, start, shape)
            a = zarr.open_array(str(out / "0"), mode="r")
            self.assertEqual(a.shape, shape)
            self.assertEqual(a.chunks, (64, 64, 64))
            self.assertEqual(a.dtype, np.uint8)
            self.assertEqual(a[17313, 2013, 2352], 255)
            self.assertEqual(a[17304, 2003, 2312], 128)
            self.assertEqual(a[17302, 2001, 2309], 0)
            self.assertEqual(a[0, 0, 0], 0)
            self.assertEqual(a[17558, 2256, 2564], 1)
            self.assertEqual(a[17559, 2256, 2564], 0)
            v = a[view(start)]
            np.testing.assert_array_equal((v.astype(float) - 1.0) / 254.0, score)
            self.assertEqual(len([f for f in (out / "0").glob("*/*/*") if f.name.isdigit()]), 125)
            with self.assertRaises(FileExistsError):
                write_overlay(out, score, start, shape)
            with self.assertRaises(ValueError):
                write_overlay(out, score, [-1, 0, 0], shape)


if __name__ == "__main__":
    unittest.main()
