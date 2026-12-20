"""Small solver, gap and export checks. No external data."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from .data import read_xyz, sha
from .polar import LIB, build, quads, unfold
from .unroll import area_cosine, connected, export, screen, xyz


def phantom(hand=-1):
    """Three turns of a discrete helix with an integer step every eight angles."""
    x = np.zeros((6, 96, 88), dtype=np.uint8)
    for j in range(3 * 96):
        r = 42 + hand * (j // 8)
        x[:, j % 96, r - 1 : r + 2] = 240
    return x


class PeriodicSurface(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not LIB.exists():
            build()

    def test_signed_turns(self):
        for hand in [-1, 1]:
            z, t, r = unfold(phantom(hand), hand=hand).T
            t = t - t.min()
            self.assertEqual(len(t), 6 * 96 * 3)
            self.assertEqual(len(np.unique(t + z * 288)), len(t))
            self.assertTrue(np.array_equal(2 * (42 + hand * (t // 8)), r))

    def test_pin(self):
        x = phantom()
        z, t, r = unfold(x, pins=[[0, -96, 84], [1, 0, 60], [1, 96, 36]]).T
        self.assertEqual(t.min(), -96)
        self.assertEqual(t.max(), 191)
        self.assertTrue(np.array_equal(2 * (42 - (t + 96) // 8), r))
        self.assertEqual(len(unfold(x, pins=[[1, 96, 37]])), 0)
        self.assertEqual(len(unfold(x, pins=np.empty((0, 3)))), 0)

    def test_gap(self):
        x = phantom()
        x[:, 42, :] = 0
        z, t, r = unfold(x).T
        self.assertFalse((t % 96 == 42).any())
        self.assertLessEqual(len(t), 6 * 95)
        self.assertEqual(len(unfold(np.zeros_like(x))), 0)

    def test_screen(self):
        x = np.full((3, 8193), -1, dtype=np.int16)
        x[:, 0] = 100
        x[:, 8192] = 78
        report = {}
        keep = screen(x, report)
        self.assertEqual(report["spacing_violations"], 3)
        self.assertFalse(keep.any())
        x[:, 8192] = 76
        self.assertEqual(screen(x, report).sum(), 6)

    def test_connected(self):
        mask = np.zeros((16, 21), bool)
        mask[:4, :4] = True
        mask[3:, 3:] = True
        k, m = connected(mask, {})
        self.assertEqual(m.sum(), 12 * 17)
        np.testing.assert_array_equal(quads(k), m)

    def test_export(self):
        x = np.array([[2000, 1999, 1998], [1999, 1997, 1998], [1999, 1998, -1]], dtype=np.int16)
        ctr = np.array([3100, 3450])
        q = xyz(x, 4992, -139, ctr, 0, 3)
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder) / "test.tifxyz"
            digest = export(dest, x, 4992, -139, ctr)
            self.assertEqual(digest, sha(q))
            np.testing.assert_array_equal(q, read_xyz(dest))
        a, b, c, d = q[0, 0], q[0, 1], q[1, 1], q[1, 0]
        u, v = np.cross(b - a, c - a), np.cross(c - a, d - a)
        area, cosine = area_cosine(x)
        self.assertAlmostEqual(
            float(area[0, 0]), float(0.5 * (np.linalg.norm(u) + np.linalg.norm(v))), 3
        )
        self.assertAlmostEqual(
            float(cosine[0, 0]), float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))), 3
        )


if __name__ == "__main__":
    unittest.main()
