# SPDX-License-Identifier: MIT
"""In-memory checks for the depth convention and first-grid scores."""
import unittest
from types import SimpleNamespace
import numpy as np

from . import ink_reread as ir
from .ink_first import ap_reached, measure


class First(unittest.TestCase):
    def setUp(self):
        r, c = np.indices((128, 128), dtype="f4") * 2
        self.mesh = np.stack((r, c, np.full_like(r, 127.5)), -1)
        self.ramp = np.broadcast_to(np.arange(256, dtype="u1"), (256,) * 3)

    def test_support(self):
        block, valid = ir.slab(self.ramp, self.mesh)
        self.assertTrue(valid.all())
        self.assertEqual(block.shape, (255, 255, 18))
        self.assertTrue(np.all(np.sort(block, axis=2) == np.arange(119, 137)))
        self.mesh[5:13, 20:43] = np.nan
        seen = []

        def check(a, mask):
            seen.append(a)
            return np.where(mask, a[..., 0] / 255.0, 0)

        p, ok = ir.reread(self.ramp, self.mesh, check)
        self.assertEqual(len(seen), 2)
        self.assertFalse(ok[15, 50])
        self.assertEqual(p[15, 50], 0)
        np.testing.assert_allclose(p[ok], 0.5)

    def test_registered_points(self):
        chart = SimpleNamespace(center=np.full(3, 127.5), ax=np.eye(3), shift=127.5)
        v = np.ones((255, 255), bool)
        p = np.indices(v.shape, dtype="f4")[1] / 255
        q = np.array([[60.1, 81.75, 127.5], [100.5, 68.5, 132.5], [254.9, 0.1, 123]])
        d, score = measure(chart, self.mesh, p, v, q)
        np.testing.assert_allclose(d, [0, 5, np.inf], atol=1e-5)
        np.testing.assert_allclose(score[:2], q[:2, 1] / 255)

    def test_missed_and_tied(self):
        label = np.array([True, False, True, False])
        score = np.array([0.75, 0.75, 1.0, 0.0])
        self.assertEqual(ap_reached(label, score, np.array([True, True, False, True])), 0.25)
        self.assertEqual(ap_reached(label, score, np.zeros(4, bool)), 0)
        self.assertIsNone(ap_reached(label & False, score, label))


if __name__ == "__main__":
    unittest.main()
