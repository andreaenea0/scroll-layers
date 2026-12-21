"""Run with python -m unittest recto.stack.test_intervals. No scan files required."""

import unittest

import numpy as np

from .intervals import estimate, find_runs, project, stack


class Intervals(unittest.TestCase):
    def setUp(self):
        self.mask = np.ones((15, 18), bool)
        self.mask[3:7, 5:7] = False
        self.n = int(self.mask.sum())
        self.t = np.full(self.n, 48.0)
        self.x = np.zeros((self.n, 58), np.uint8)

    def test_empty(self):
        for k in (1, 2, 3):
            q, edge = stack(self.mask, self.t, self.x, k)
            true = np.arange(1, k + 1) * 48 / (k + 1)
            np.testing.assert_allclose(q, np.tile(true, (self.n, 1)), atol=0.00001)
            self.assertEqual(float(np.abs(edge).max()), 0)

    def test_spacing(self):
        t = np.array([9.0, 40.0, 110.0])
        q = project(np.array([[4.0, 7.0, 6.0], [38.0, 5.0, 12.0], [20.0, 6.0, 108.0]]), t)
        space = np.diff(np.column_stack([np.zeros(len(q)), q, t]), axis=1)
        self.assertTrue((space >= np.minimum(4.5, t[:, None] / 4)).all())

    def test_bands(self):
        for z in (0, 10, 26, 38, 48):
            self.x[:, z + 3 : z + 6] = 255
        self.x[17] = 0
        p, n = find_runs(self.x, self.t)
        self.assertEqual(n[17], 0)
        self.assertEqual(p[0].tolist(), [10, 26, 38])
        q, _ = stack(self.mask, self.t, self.x, 3)
        np.testing.assert_allclose(q, np.tile([10, 26, 38], (self.n, 1)), atol=0.08)

    def test_bad(self):
        for k in (0, 4):
            with self.assertRaises(ValueError):
                stack(self.mask, self.t, self.x, k)
        with self.assertRaises(ValueError):
            stack(self.mask, self.t, self.x[:, :8], 2)

    def test_reverse(self):
        from between import bracket

        y, x = np.indices(self.mask.shape, dtype=float)
        a = np.stack([x, y, np.zeros_like(x)], axis=-1)
        b = a + [0.0, 0.0, 48.0]
        r = bracket(a, b)
        s = bracket(b, a)

        def profiles(g, levels):
            x = np.zeros((len(g.width), 58), dtype=np.uint8)
            for z in levels:
                x[:, z + 3 : z + 6] = 1
            return x

        z, delta = estimate(r, s, profiles(r, [12, 29]), profiles(s, [19, 36]), 2)
        self.assertGreater(np.isfinite(delta).sum(), 180)
        np.testing.assert_allclose(z, np.tile([12.1, 29.1], (len(z), 1)), atol=0.03)


if __name__ == "__main__":
    unittest.main()
