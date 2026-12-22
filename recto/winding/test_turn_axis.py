# SPDX-License-Identifier: MIT
"""Synthetic winding, end perturbations and missing CT."""
import unittest
import cv2
import numpy as np
from recto.winding.test_turn import synthetic
from recto.winding import turn_axis as model


def make(first, last, outward=False):
    scan, _ = synthetic()
    a = np.array([first, last])
    r = 110 - 20 * a / (2 * np.pi)
    xy = 140 + r[:, None] * np.column_stack([np.cos(a), np.sin(a)])
    if outward:
        scan = scan[:, ::-1, :]
        xy = xy[::-1].copy()
        xy[:, 1] = 279 - xy[:, 1]
    return scan, np.column_stack([xy, [32, 80]])


class TestAxis(unittest.TestCase):
    def test_synthetic(self):
        for outward in (False, True):
            for start, stop in ((0, 3 * np.pi), (0.36, 3 * np.pi - 0.62)):
                with self.subTest(outward=outward, start=start):
                    scan, marks = make(start, stop, outward)
                    q, info = model.reconstruct(scan, marks, (32, 80), (0, 0, 280, 280), rays=256)
                    np.testing.assert_allclose(q[[0, -1], [0, -1]], marks, rtol=0, atol=1e-4)
                    self.assertEqual(info["contact_pairs"], 0)
                    self.assertEqual(info["order_warnings"], 0)
                    self.assertEqual(info["opposing_neighbors"], 0)
                    self.assertEqual(info["opposing_triangles"], 0)
                    self.assertAlmostEqual(info["pitch"], -20 if outward else 20, delta=1)
                    if outward:
                        q = q[:, ::-1].copy()
                        q[..., 1] = 279 - q[..., 1]
                    x, y = q[..., 0] - 140, q[..., 1] - 140
                    angle = np.unwrap(np.arctan2(y, x), axis=1)
                    expected = 110 - 20 * angle / (2 * np.pi)
                    self.assertLess(float(np.max(abs(np.hypot(x, y) - expected))), 4)

    def test_empty(self):
        scan, marks = synthetic()
        with self.assertRaises(ValueError):
            model.reconstruct(np.zeros_like(scan), marks, (32, 80), (0, 0, 280, 280), rays=256)


if __name__ == "__main__":
    cv2.setNumThreads(1)
    unittest.main()
