# SPDX-License-Identifier: MIT
import unittest
import numpy as np
from . import ink_box, ink_box_testbed


class TestCell(unittest.TestCase):
    def test_corner(self):
        low = np.array([7808, 3904, 3776])
        cell = low // 64 + 3
        corners = ink_box.corners(cell, low + 448)
        self.assertEqual(len(np.unique(corners, axis=0)), 8)
        np.testing.assert_array_equal(corners.min(0), low)
        np.testing.assert_array_equal(corners.max(0) + 256, low + 448)
        for t in (cell + 1, cell * 0, cell + 0.0, cell[:2]):
            with self.assertRaises(ValueError):
                ink_box.corners(t, low + 448)

    def test_no_labels(self):
        ids = np.repeat([[3, 4, 5], [4, 4, 6], [9, 9, 9], [3, 4, 8]], [512, 512, 511, 512], axis=0)
        row = dict(xyz=(ids * 64 + 62)[:, ::-1], known=np.ones(len(ids), bool))
        sites = ink_box_testbed.cells(row)
        np.testing.assert_array_equal(sites, [[3, 4, 5], [3, 4, 8]])
