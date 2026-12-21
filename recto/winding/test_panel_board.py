# SPDX-License-Identifier: MIT
"""Numerical checks only. Run as a script to avoid loading any predictors."""
import unittest
import numpy as np

if __package__:
    from .panel_board import MASK, metrics, rgb
else:
    from panel_board import MASK, metrics, rgb


class SyntheticBoard(unittest.TestCase):
    def test_ties_mask_and_plane_order(self):
        labels = np.array([[True, False, True], [True, False, False]])
        known = np.array([[True, True, False], [True, True, False]])
        data = np.full((3, 2, 3), np.nan, np.float32)
        data[:, known] = [[0.25, 0.25, 0.75, 0.0], [0.125, 0.5, 0.25, 0.5], [0.375, 0.0, 0.75, 0.0]]
        result = metrics(labels, known, data)
        self.assertAlmostEqual(result["center_ap"], (1 + 2 / 3) / 2)
        self.assertAlmostEqual(result["minus12_ap"], (1 / 3 + 2 / 4) / 2)
        self.assertAlmostEqual(result["plus12_ap"], 1.0)
        self.assertAlmostEqual(result["center_higher"], 0.5)
        self.assertAlmostEqual(result["margin"], 0.125)
        with self.assertRaises(ValueError):
            metrics(labels, known, data.transpose(0, 2, 1))
        data[0, 1, 0] = 1.01
        with self.assertRaises(ValueError):
            metrics(labels, known, data)

    def test_lookup(self):
        levels = np.array([0.0, 0.5, 1.0, np.nan])
        known = np.array([True, True, True, False])
        np.testing.assert_array_equal(rgb(levels, known), [[255] * 3, [127] * 3, [0] * 3, MASK])
        np.testing.assert_array_equal(
            rgb(levels == 1, known)[[0, 2, 3]], [[255] * 3, [0] * 3, MASK]
        )


if __name__ == "__main__":
    unittest.main()
