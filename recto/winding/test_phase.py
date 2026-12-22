# SPDX-License-Identifier: MIT
"""Geometry checks for the one-mark command without data or weights."""
import unittest
from types import SimpleNamespace
import numpy as np
from . import ink_phase as phase


class Single(unittest.TestCase):
    def test_bounds(self):
        shape = (1000, 900, 700)
        g = phase.centered(shape, [500, 300, 120], [3, 2, 2])
        np.testing.assert_array_equal(g.min(0), [180, 76, 0])
        np.testing.assert_array_equal(g.max(0), [564, 268, 192])
        with self.assertRaises(ValueError):
            phase.centered(shape, [900, 0, 50], [1, 1, 1])
        with self.assertRaises(ValueError):
            phase.centered(shape, [300, 200, 50], [1, 1, 4])

    def test_zyx(self):
        # The field uses global Z, while knots use local Z.
        obj = SimpleNamespace(base=np.array([50, 10, 20]), ax=np.eye(3)[[1, 2, 0]])
        y, x = np.indices((7, 11), dtype=float)
        grid = np.stack([y * 0 + 12.25, y + 3, x + 4], axis=2)
        grid[0, 0] = np.nan
        volume = np.broadcast_to(np.arange(160, dtype="u1")[:, None, None], (160, 60, 65))
        profiles = phase.band(obj, grid, None, phase.local_m7(volume))
        self.assertEqual(profiles.shape, (4, 6, 97))
        self.assertTrue(np.isnan(profiles[0, 0]).all())
        np.testing.assert_allclose(profiles[2, 3], np.arange(-48, 49) + 62.25)
        with self.assertRaises(ValueError):
            phase.band(obj, grid, None, phase.local_m7(volume[:100]))

    def test_phase(self):
        seed = np.array([[19.0, 27.0]])
        h = np.zeros((39, 55), "f")
        z = np.arange(-48, 49, dtype="f")
        raw = np.broadcast_to(255 * np.exp(-0.5 * ((z - 3 + 6) % 12 - 6) ** 2), (*h.shape, 97)).copy()
        d, info = phase.branch(raw, h, seed)
        self.assertEqual(info["crest"], 3)
        self.assertLess(float(np.max(abs(d - 3))), 1)
        with self.assertRaises(ValueError):
            phase.branch(raw * 0, h, seed)

    def test_ct(self):
        y, x = np.indices((45, 45))
        seed = np.array([[22.0, 22.0]])
        tilt = 0.06 * (y - 22) * 4 - 0.04 * (x - 22) * 4
        z = np.arange(-48, 49) - tilt[..., None]
        raw = (120 + 45 * np.cos(2 * np.pi * z / 15)).astype("f4")
        a, info = phase.contrast(raw, seed)
        self.assertLess(np.median(abs(a - tilt)), 0.5)
        self.assertEqual(info["crest"], 0)
        with self.assertRaises(ValueError):
            phase.contrast(raw * 0, seed)


if __name__ == "__main__":
    unittest.main()
