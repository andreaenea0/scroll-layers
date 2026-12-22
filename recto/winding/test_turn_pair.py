# SPDX-License-Identifier: MIT
"""Recover the signs and normal pitch without giving the winding center."""
import unittest
import numpy as np
from .test_turn import synthetic
from . import turn_pair


class TestPair(unittest.TestCase):
    def test_inward_and_outward(self):
        for outward in (False, True):
            scan, marks = synthetic()
            if outward:
                scan = scan[:, ::-1, :]
                marks = marks[::-1].copy()
                marks[:, 1] = 279 - marks[:, 1]
            marks[:, 2] = [32, 80]
            with np.errstate(divide="raise", invalid="raise"):
                q, info = turn_pair.reconstruct(
                    scan, marks, (32, 80), (0, 0, 280, 280), rays=256,
                )
            np.testing.assert_allclose(q[[0, -1], [0, -1]], marks, rtol=0, atol=1e-4)
            self.assertEqual(info["contact_pairs"], 0)
            self.assertEqual(info["order_warnings"], 0)
            self.assertAlmostEqual(info["pitch"], -20 if outward else 20, delta=1)
            if outward:
                q = q[:, ::-1].copy()
                q[..., 1] = 279 - q[..., 1]
            x, y = q[..., 0] - 140, q[..., 1] - 140
            angle = np.unwrap(np.arctan2(y, x), axis=1)
            expected = 110 - 20 * angle / (2 * np.pi)
            self.assertLess(float(np.max(abs(np.hypot(x, y) - expected))), 4)

    def test_uniform_scan(self):
        scan, marks = synthetic()
        with self.assertRaises(ValueError):
            turn_pair.reconstruct(
                np.zeros_like(scan), marks, (32, 80), (0, 0, 280, 280), rays=256,
            )


if __name__ == "__main__":
    unittest.main()
