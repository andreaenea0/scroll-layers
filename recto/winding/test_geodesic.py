# SPDX-License-Identifier: MIT
"""End-to-end tests on a moving, curved synthetic sheet."""
import unittest
import numpy as np
from . import geodesic


def phantom():
    z, y, x = np.ogrid[:128, :144, :176]
    edge = 65 + 5.0 * np.cos((x - 88) / 30.0) + (z - 64) / 8.0
    scan = np.where((y <= edge) & (y >= edge - 15), 180, 34).astype("u1")
    return scan, edge[:, 0]


class TestGeodesic(unittest.TestCase):
    def test_motion_both_ends(self):
        scan, edge = phantom()
        for z, side in [(32, 1), (64, 1), (96, -1)]:
            x = np.array([28, 85, 147])[::side]
            xyz = np.column_stack([x, edge[z, x], np.full(3, z)])
            grid, report = geodesic.reconstruct(scan, xyz, [32, 96], [0, 0, 176, 144], side)
            row, pins = report["guide_row"], report["guide_columns"]
            np.testing.assert_allclose(grid[row, pins], xyz, rtol=0, atol=1e-4)
            self.assertEqual(len(grid), 17)
            self.assertEqual(report["contact_pairs"], 0)
            self.assertEqual(report["opposing_triangles"], 0)
            self.assertEqual(report["opposing_neighbors"], 0)
            u, v, w = grid.transpose(2, 0, 1)
            truth = edge[np.rint(w).astype(int), np.rint(u).astype(int)]
            # The fitted surface lies inside the bright slab. Require every
            # sample to stay within one grid pitch of the marked interface.
            self.assertLess(float(np.max(abs(v - truth))), 4.0)
            opposite, _ = geodesic.reconstruct(scan, xyz[::-1], [32, 96], [0, 0, 176, 144], -side)
            np.testing.assert_allclose(grid, opposite[:, ::-1], atol=0.1, rtol=0)

    def test_bad_planes(self):
        scan, _ = phantom()
        with self.assertRaises(ValueError):
            geodesic.reconstruct(
                scan, np.array([[30, 65, 64], [100, 65, 68]]), [32, 96], [0, 0, 176, 144]
            )


if __name__ == "__main__":
    unittest.main()
