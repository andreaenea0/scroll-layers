# SPDX-License-Identifier: MIT
"""Test alternative-phase evidence and the co-vote rule."""
import unittest
import numpy as np
from .ink_cycle import decide, candidates


class Choices(unittest.TestCase):
    def setUp(self):
        y, x = np.indices((33, 33))
        self.base = y / 10
        self.curve = x / 3 + 10
        self.bank = np.array([self.base, self.base + 0.1, self.curve, self.curve + 0.2, self.curve + 0.3])
        self.crests = np.zeros(5)

    def test_vote(self):
        k, meta = decide(self.bank, self.crests, self.base)
        self.assertIn(k, (0, 1))
        self.assertTrue(meta["split"])
        self.assertEqual(meta["votes"], [2, 2, 3, 3, 3])
        self.crests[0] = -9
        self.assertEqual(decide(self.bank, self.crests, self.base)[0], 2)

    def test_retain(self):
        self.bank[:2] = self.curve - 12
        self.assertEqual(decide(self.bank, self.crests, self.base)[0], 2)
        self.bank[:2] = self.curve
        k, meta = decide(self.bank, self.crests, self.base)
        self.assertFalse(meta["split"])
        self.assertEqual(k, 2)

    def test_flat(self):
        raw = np.broadcast_to(
            255 * np.exp(-0.5 * ((np.arange(-48, 49) + 6) % 12 - 6) ** 2), (33, 33, 97)
        ).astype("f")
        d, k, info = candidates(raw, np.zeros_like(self.base), np.array([[16.0, 16.0]]))
        self.assertEqual(k, 2)
        self.assertLess(float(np.max(abs(d[k]))), 0.1)


if __name__ == "__main__":
    unittest.main()
