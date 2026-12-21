# SPDX-License-Identifier: MIT
"""Check all depth choices, the edge bound and the position in the full scan."""
import unittest
import numpy as np
from .point_patch import bounded, extract


class Patch(unittest.TestCase):
    def test_limit(self):
        y = np.random.default_rng(744).normal(72, 40, (65, 65))
        p = bounded(y)
        self.assertAlmostEqual(p[32, 32], 72)
        for k in (0, 1):
            self.assertLess(float(np.max(np.abs(np.diff(p, axis=k)))), 2.221)

    def test_axis(self):
        for i in range(3):
            shape = (151, 161, 175)
            seed = np.array([74, 81, 101])
            a = np.arange(shape[i]) - seed[i]
            line = (85 + 80 * np.exp(-0.5 * ((a - 2) / 2.8) ** 2)).astype("u1")
            vol = np.broadcast_to(
                line.reshape([len(line) if k == i else 1 for k in range(3)]), shape
            )
            q, axis = extract(vol, seed[::-1])
            self.assertEqual(axis, "zyx"[i])
            self.assertEqual(q.shape, (33, 33, 3))
            self.assertTrue(np.array_equal(q[16, 16], seed[::-1]))
            self.assertLess(float(np.max(np.abs(q[..., 2 - i] - seed[i]))), 2.0)
            for k in (0, 1):
                self.assertLess(float(np.max(np.linalg.norm(np.diff(q, axis=k), axis=-1))), 6.0)

    def test_invalid(self):
        a = np.zeros((145,) * 3, "u1")
        for seed in ([72, 72, 72], [71, 72, 72], [72.5, 72, 72]):
            with self.assertRaises(ValueError):
                extract(a, seed)


if __name__ == "__main__":
    unittest.main()
