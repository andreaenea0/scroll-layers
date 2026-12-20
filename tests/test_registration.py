"""Check sign, units, locks and fail-closed behavior of registration."""
import unittest

import numpy as np

from scroll_layers._registration import register
from scroll_layers.span import Guides, span


def synthetic():
    z, y, x = np.indices((100, 220, 200), dtype=np.float32)
    height = 50.+5.*np.sin(np.pi*(y-40.)/140.)
    image = 74.+91.*np.exp(-.5*((z-height)/2.4)**2)
    image += 25.*np.exp(-.5*((z-height-9.)/2.5)**2)
    s, t = np.indices((8, 7), dtype=float)
    grid = np.stack((30.+20.*t, 40.+20.*s, np.full_like(t, 50.)), axis=-1)
    target = grid.copy()
    target[..., 2] += 5.*np.sin(np.pi*s/7.)
    return image.astype(np.uint8), grid, target


class TestRegistration(unittest.TestCase):
    def test_move_toward_layer_and_lock_both_curves(self):
        image, xyz, reference = synthetic()
        start = xyz.copy()
        updated = register(image, xyz)
        np.testing.assert_array_equal(xyz, start)
        np.testing.assert_array_equal(updated[[0, -1]], start[[0, -1]])
        for t in (updated, register(image, xyz[::-1])[::-1]):
            self.assertLess(np.linalg.norm(t-reference), .6*np.linalg.norm(start-reference))

    def test_only_free_vertices_can_move(self):
        image, xyz, ref = synthetic()
        free = np.zeros(xyz.shape[:2], dtype=bool)
        free[2:6, 2:5] = True
        g = np.where(free[..., None], xyz, ref)
        result = register(image, g, free=free)
        np.testing.assert_array_equal(result[~free], ref[~free])
        self.assertLess(np.linalg.norm(result-ref), np.linalg.norm(g-ref))

    def test_invalid_args(self):
        v = np.ones((8, 8, 8), np.uint8)
        x = np.zeros((3, 5, 3))
        for kw in (dict(passes=0), dict(free=np.zeros((3, 5))), dict(free=np.ones((5, 3), bool))):
            with self.assertRaises(ValueError):
                register(v, x, **kw)
        x[0, 0] = np.nan
        with self.assertRaises(ValueError):
            register(v, x)

    def test_no_faces_without_ct(self):
        image, xyz, _ = synthetic()
        g = Guides([0, 7], [0, 3, 6], xyz[[0, -1], ::3])
        result = span(np.zeros_like(image), g, fit="register")
        self.assertFalse(result.valid.any())
        self.assertTrue((result.xyz == -1.).all())

    def test_guide_positions_survive(self):
        image, xyz, _ = synthetic()
        g = Guides([0, 7], [0, 3, 6], xyz[[0, -1], ::3])
        output = span(image, g, fit="register")
        self.assertTrue(output.valid.all())
        np.testing.assert_array_equal(output.xyz[[0, -1], ::3], g.xyz)


if __name__ == "__main__":
    unittest.main()
