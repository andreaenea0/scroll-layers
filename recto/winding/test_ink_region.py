"""Check grid boundaries, byte levels and cached overlaps without weights or CT files."""

from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import zarr

from . import ink_region as reg
from .ink_tiles import tent


class RegionTest(unittest.TestCase):
    def test_end(self):
        for size in (256, 257, 312, 447, 448, 449, 510, 612, 1265):
            grid = reg.starts(size, 0, size)
            self.assertEqual(grid[-1], size - 256)
            for x in range(size):
                choices = [p for p in grid if p <= x < p + 256]
                self.assertTrue(len(choices))
                self.assertEqual(reg.starts(size, x, x + 1), choices)
        for args in [(200, 0, 50), (512, -1, 6), (512, 10, 9), (512, 6, 513)]:
            with self.assertRaises(ValueError):
                reg.starts(*args)

    def test_tent(self):
        lo = np.array([181, 181, 181])
        hi = lo + 75
        value = reg.weights((0, 0, 0), lo, hi)
        x = np.indices(value.shape).reshape(3, -1).T + lo
        np.testing.assert_array_equal(value.ravel(), tent(x))

    def test_overlay(self):
        scan = np.zeros((256, 256, 448), "u1")
        a = np.array([117, 120, 190])
        b = np.array([124, 135, 267])

        def fake(raw, line, p, lo, hi, read):
            return np.full(tuple(hi - lo), int(p[2] > 0), "f4"), 1

        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            first = root / "first.zarr"
            with patch.object(reg, "predict", side_effect=fake):
                info = reg.render(scan, a, b, None, None, first, root / "temp")
                self.assertEqual(info["reader_calls"], 2)
            result = zarr.open_group(str(first), mode="r")["0"]
            q = np.indices(tuple(b - a)).reshape(3, -1).T + a
            v = tent(q) * np.all(q < 256, axis=1)
            w = tent(q - [0, 0, 192]) * (q[:, 2] >= 192)
            expected = 1 + np.rint(254 * w / (v + w))
            np.testing.assert_array_equal(result[reg.slices(a, b)].ravel(), expected)
            self.assertEqual(np.count_nonzero(result[:]), len(q))
            with patch.object(reg, "predict", side_effect=AssertionError):
                resume = reg.render(scan, a, b, None, None, root / "next.zarr", root / "temp")
                self.assertEqual(resume["reused"], 2)
            scan[0, 0, 0] = 1
            with patch.object(reg, "predict", side_effect=fake):
                changed = reg.render(scan, a, b, None, None, root / "changed.zarr", root / "temp")
                self.assertEqual(changed["reused"], 1)
            with self.assertRaises(ValueError):
                reg.render(scan, a, b, None, None, first)


if __name__ == "__main__":
    unittest.main()
