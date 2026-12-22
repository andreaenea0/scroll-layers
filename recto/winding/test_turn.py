# SPDX-License-Identifier: MIT
"""End-to-end winding example with synthetic CT."""
import unittest
import numpy as np
from . import turn


def synthetic():
    y, x = np.indices((280, 280), dtype=float) - 140
    phase = np.mod(np.arctan2(y, x), 2 * np.pi) / (2 * np.pi)
    # Radius decreases by 20 voxels every clockwise turn.
    f = (np.hypot(y, x) + 20 * phase - 110) % 20
    plane = np.where((f < 10) | (f > 18), 190, 31).astype("u1")
    scan = np.broadcast_to(plane, (112, *plane.shape))
    marks = np.array([[250, 140, 56], [60, 140, 56]], dtype=float)
    return scan, marks


class TestTurn(unittest.TestCase):
    def test_follow_spiral(self):
        scan, marks = synthetic()
        q, info = turn.reconstruct(
            scan, marks, (32, 80), (0, 0, 280, 280), [140, 140], (54, 124), 20,
            turns=1, rays=256,
        )
        self.assertEqual(info["contact_pairs"], 0)
        self.assertEqual(info["order_warnings"], 0)
        self.assertEqual(info["opposing_neighbors"], 0)
        np.testing.assert_allclose(q[6, [0, -1]], marks, rtol=0, atol=1e-4)
        x, y = q[:, :, 0] - 140, q[:, :, 1] - 140
        t = np.unwrap(np.arctan2(y, x), axis=1)
        radius = np.hypot(x, y)
        self.assertLess(float(np.max(abs(radius - (110 - 20 * t / (2 * np.pi))))), 4.0)

    def test_guide_plane(self):
        scan, marks = synthetic()
        marks[-1, -1] += 1
        with self.assertRaises(ValueError):
            turn.reconstruct(scan, marks, (32, 80), (0, 0, 280, 280), [140, 140], (54, 124), 20)


if __name__ == "__main__":
    unittest.main()
