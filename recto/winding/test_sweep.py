"""Analytic checks for the cylindrical extractor and its compact storage."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.ndimage import label

from .polar import quads
from .solver import incident
from .sweep import WIDTH, clusters, estimate, make_grid, read, split, support, write


class SweepTest(unittest.TestCase):
    def field(self):
        x = np.zeros((12, WIDTH, 81), dtype="u1")
        x[:, :, 10:13] = 255
        x[:, :, 31:35] = 255
        return x

    def test_separate_rings(self):
        x = self.field()
        motion = estimate(x)
        n, ptr, data = clusters(x, motion)
        self.assertEqual(n, 12 * WIDTH * 2)
        self.assertEqual(ptr.tolist(), [0, 12 * WIDTH, 24 * WIDTH])
        self.assertEqual(set(np.unique(data["r"])), {22, 65})
        for i, j in zip(ptr, ptr[1:]):
            c, r = make_grid(data[i:j], len(x))
            self.assertEqual(r.shape, x.shape[:2])
            self.assertTrue(support(r, motion, c).all())

    def test_empty(self):
        x = self.field()
        n, ptr, data = clusters(np.zeros_like(x), None)
        self.assertEqual((n, len(data)), (0, 0))
        self.assertEqual(ptr.tolist(), [0])

    def test_close_pair(self):
        x = self.field()
        x[:, :, 15:18] = 255
        n, ptr, data = clusters(x, None)
        self.assertEqual(n, 12 * WIDTH)
        self.assertEqual(set(np.unique(data["r"])), {65})

    def test_full_height_gap(self):
        x = self.field()
        x[:, :, 31:35] = 0
        x[:, 1200:1400] = 0
        a, ptr, data = clusters(x, None)
        self.assertEqual(a, (WIDTH - 200) * len(x))
        self.assertEqual(len(ptr), 2)
        c, g = make_grid(data, len(x))
        self.assertTrue((g > 0).all())
        self.assertEqual(g.shape[1], WIDTH - 200)

    def test_split(self):
        x = np.full((8, 18), 500, dtype="i2")
        x[:, 9] = -1
        a = list(split(x, 0, threshold=3))
        self.assertEqual(len(a), 2)
        for z, c, r, valid in a:
            self.assertTrue(np.array_equal(incident(valid), r > 0))
            self.assertTrue(np.array_equal(quads(r > 0), valid))
            self.assertEqual(label(valid)[1], 1)

    def test_packed(self):
        x = self.field()
        _, ptr, data = clusters(x, None)
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            table = write(out, 4992, len(x), ptr, data, None)
            for i, rec in enumerate(table):
                r = read(out / "z04992" / f"{i:04d}.blosc", rec)
                self.assertEqual(rec["cells"], (len(x) - 1) * (WIDTH - 1))
                self.assertEqual(rec["vertices"], r.size)
                self.assertGreater(rec["area"], 0)


if __name__ == "__main__":
    unittest.main()
