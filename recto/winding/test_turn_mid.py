# SPDX-License-Identifier: MIT
"""Marks need not share one XY section."""
import unittest
import numpy as np
from .test_turn import synthetic
from . import turn_mid


class TestMiddle(unittest.TestCase):
    def test_independent_ends(self):
        scan, marks = synthetic()
        for pair in [(32, 80), (80, 32), (56, 56)]:
            marks[:, 2] = pair
            q, info = turn_mid.reconstruct(
                scan, marks, (32, 80), (0, 0, 280, 280), [140, 140],
                (54, 124), 20, turns=1, rays=256,
            )
            self.assertEqual(info["contact_pairs"], 0)
            self.assertEqual(info["order_warnings"], 0)
            self.assertEqual(info["solve_z"], 56)
            selected = q[info["mark_rows"], info["mark_columns"]]
            np.testing.assert_allclose(selected, marks, rtol=0, atol=1e-4)
            self.assertLess(float(np.max(abs(q[:, 0, :2] - marks[0, :2]))), 4)


if __name__ == "__main__":
    unittest.main()
