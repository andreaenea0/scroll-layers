# SPDX-License-Identifier: MIT
"""Tests of orientation, missing pixels, padding and pair counting."""
import unittest
import numpy as np
from . import ink_cube, read_one, read_one_testbed


class ReadOne(unittest.TestCase):
    def setUp(self):
        self.ct = np.random.default_rng(42).integers(1, 256, (141, 107, 18), dtype="u1")
        self.ok = np.ones(self.ct.shape[:2], bool)
        self.ok[:13] = False
        self.ct[~self.ok] = 0

    def test_face_parity(self):
        def model(x):
            return ((0.2 * x[..., 2] + 0.8 * x[..., 16]) / 255).astype("f4")

        old = ink_cube.face_scores(model, self.ct, self.ok)
        new = read_one.read(self.ct, self.ok, lambda v, m: model(v))
        np.testing.assert_array_equal(new, old)

    def test_boundary_and_alignment(self):
        a = np.tile(self.ct, (3, 4, 1))
        ok = np.tile(self.ok, (3, 4))
        a[..., 9] = a[..., 8]

        def model(x, m):
            assert x.shape[:2] == m.shape and x.shape[-1] == 17
            assert np.all(x[~m] == 0)
            return x[..., 8].astype("f4") / 255

        for arm in (False, True):
            pred = read_one.read(a, ok, model, face=arm)
            np.testing.assert_allclose(pred, a[..., 9] / 255, atol=1.0e-6)
        a[0, 0, 2] = 2
        with self.assertRaises(ValueError):
            read_one.read(a, ok, model)

    def test_pairs(self):
        known = np.ones((2, 6), bool)
        index = np.array([1, 0, 5, 4, 6, 10])
        y = np.array([0, 1, 1, 0, 0, 1], bool)
        keep = np.array([1, 1, 1, 1, 1, 0], bool)
        p = np.array([0.5, 0.9, 0.5, 0.1, 0.2, 0.9])
        self.assertEqual(
            read_one_testbed.pairs(known, index, y, keep, p), dict(count=3, reached=2, wins=1.5)
        )


if __name__ == "__main__":
    unittest.main()
