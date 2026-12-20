"""Mask invariants and normal sampling on small analytic CT fixtures."""

import unittest
import numpy as np

from scroll_layers.fiber import _attached, _contrast, filter_fibers
from scroll_layers.trace import DEFAULT_LIMIT, Trace


def grid():
    z, x = np.mgrid[0:13, 0:37]
    return np.stack((x*10.+10., 0.*x+32., z*20.+10.), axis=-1)


def textured():
    # Sheet faces XZ with horizontal fibers parallel to X.
    z, y, x = np.ogrid[:264, :64, :384]
    return np.uint8(73.+0*x+np.exp(-.5*((y-32.)/2.)**2)*(56.+20.*np.cos(z*.75)))


def flat(limit=DEFAULT_LIMIT):
    return Trace(grid(), np.ones((13, 37), bool), np.full((13, 37), 14.), limit)


class TestFibers(unittest.TestCase):
    def test_strong_fiber_peak(self):
        image = textured()
        patch = flat()
        f = _contrast(image, patch.xyz, patch.valid)
        self.assertGreater(float(f.min()), 1.)
        selected = filter_fibers(image, patch)
        self.assertTrue(selected.faces.all())
        np.testing.assert_array_equal(selected.xyz, patch.xyz)
        self.assertTrue(np.isfinite(selected.disagreement).all())

    def test_no_response_on_constant_region(self):
        patch = flat()
        old = patch.xyz.copy()
        result = filter_fibers(np.full((264, 64, 384), 95, dtype="u1"), patch)
        self.assertFalse(result.faces.any())
        self.assertTrue(result.valid[0].all())
        self.assertTrue((result.xyz[~result.valid] == -1.).all())
        np.testing.assert_array_equal(old, patch.xyz)

    def test_mask_does_not_restore_missing_points(self):
        patch = flat()
        patch.valid[2:6, 8:12] = False
        patch.xyz[~patch.valid] = -1.
        t = filter_fibers(textured(), patch)
        self.assertTrue(t.faces.any())
        self.assertFalse((t.faces & ~patch.faces).any())
        np.testing.assert_array_equal(t.xyz[t.valid], patch.xyz[t.valid])

    def test_drop_detached_rectangle(self):
        k = np.ones((13, 37), bool)
        k[5] = False
        v = _attached(k)
        self.assertTrue(v[:5].all())
        self.assertFalse(v[5:].any())

    def test_translated_block_and_bad_prompt(self):
        p = flat()
        image = textured()
        d = np.array([43., 176., 200.])
        q = Trace(p.xyz+d, p.valid, p.disagreement, p.limit)
        a = filter_fibers(image, p)
        b = filter_fibers(image, q, origin=d)
        np.testing.assert_array_equal(a.valid, b.valid)
        np.testing.assert_array_equal(a.disagreement, b.disagreement)
        with self.assertRaises(ValueError):
            filter_fibers(image, q)
        with self.assertRaises(ValueError):
            filter_fibers(image, flat(12))
        with self.assertRaises(ValueError):
            filter_fibers(image, b, origin=d)
        with self.assertRaises(ValueError):
            filter_fibers(image.astype("i2"), p)


if __name__ == "__main__":
    unittest.main()
