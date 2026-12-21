"""Cross-check histogram area against exhaustive enumeration on small grids."""

import unittest

import numpy as np

from .polar import quads
from .unroll import area_cosine
from .windows import build, rectangles


def exhaustive(x):
    mask = quads(x > 0)
    a = area_cosine(x)[0]
    best = 0.0
    short = 0
    for i, j in zip(*np.where(mask)):
        for y in range(i + 1, len(x)):
            for w in range(j + 1, x.shape[1]):
                if mask[i:y, j:w].all():
                    best = max(best, a[i:y, j:w].sum(dtype="f8"))
                    short = max(short, 2 * min(y - i, w - j))
    return best, short


class RectangleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        build()

    def test_mask(self):
        rng = np.random.default_rng(20261221)
        for _ in range(35):
            x = rng.integers(2100, 2104, (8, 9), dtype=np.int16)
            x[rng.random(x.shape) < 0.17] = -1
            r = rectangles(x)
            area, short = exhaustive(x)
            self.assertAlmostEqual(r[0, 1], area, delta=0.003)
            self.assertEqual(r[2, 0], short)
            for value, total, i, j, h, w in r:
                if value:
                    a, b, u, v = map(int, (i, j, h, w))
                    self.assertTrue((x[a : a + u + 1, b : b + v + 1] > 0).all())

    def test_blank(self):
        self.assertFalse(rectangles(np.full((6, 7), -1, dtype="<i2")).any())

    def test_strip(self):
        x = np.full((116, 201), 2000, dtype="<i2")
        x[60, :] = -1
        x[80:, 120:] = -1
        self.assertEqual(rectangles(x)[1, 2:].tolist(), [0, 0, 59, 200])

    def test_too_narrow(self):
        self.assertFalse(rectangles(np.full((54, 510), 2700, dtype="<i2"))[1].any())


if __name__ == "__main__":
    unittest.main()
