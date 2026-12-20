"""Control movement, clipping and masked-face checks for local edits."""
import unittest
import numpy as np
from scipy import ndimage as ndi

from scroll_layers.adjust import interpolate, revise, suggestions
from scroll_layers._geometry import quadrilaterals


class Edits(unittest.TestCase):
    def setUp(self):
        r, c = np.indices((31, 31))
        self.grid = np.stack((50+20.*c, 50+20.*r, 32.+r*.125), axis=2)
        self.fixed = (r % 10 == 0) & (c % 10 == 0)
        self.ok = np.ones_like(self.fixed)
        self.ok[11:13, 14:17] = False
        self.risk = 1.+11.*np.exp(-.05*((r-7)**2+(c-20)**2))

    def test_suggest(self):
        for method in ("uniform", "mixed", "risk"):
            a = suggestions(self.ok, self.risk, self.fixed, 16, policy=method)
            b = suggestions(self.ok, self.risk, self.fixed, 8, policy=method)
            self.assertEqual(len(np.unique(a, axis=0)), 16)
            np.testing.assert_array_equal(a[:8], b)
            self.assertTrue(self.ok[tuple(a.T)].all())
            self.assertFalse(self.fixed[tuple(a.T)].any())
        far = suggestions(self.ok, self.risk, self.fixed, 1, policy="mixed")
        self.assertLess(float(np.linalg.norm(far-[7, 20])), 5.)
        none = suggestions(np.zeros_like(self.ok), self.risk, self.fixed)
        self.assertEqual(none.shape, (0, 2))

    def test_edit(self):
        sites = np.array([[8, 8], [16, 20], [5, 28]])
        pos = self.grid[tuple(sites.T)]+[[1., 0., 3.5], [2., -.5, -4.], [1., 0., 1.]]
        before = self.grid.copy()
        p = interpolate(self.grid, sites, pos, self.fixed)
        np.testing.assert_array_equal(p[tuple(sites.T)], pos)
        np.testing.assert_array_equal(p[self.fixed], self.grid[self.fixed])
        data = np.ones_like(self.fixed)
        data[tuple(sites.T)] = False
        outside = ndi.distance_transform_edt(data) >= 9.
        np.testing.assert_array_equal(p[outside], self.grid[outside])
        np.testing.assert_array_equal(self.grid, before)
        self.assertTrue((p[8, 7] != self.grid[8, 7]).any())

    def test_no_invalid_geometry(self):
        site = np.array([[1, 1]])
        pos = self.grid[1, 1][None]
        for loc, target in ((site, pos+50), (site, pos+np.nan),
                            (np.array([[-1, 1]]), pos), (np.array([[10, 10]]), self.grid[10, 10][None]),
                            (np.vstack([site, site]), np.vstack([pos, pos]))):
            with self.assertRaises(ValueError):
                interpolate(self.grid, loc, target, self.fixed)
        flat = np.ones((4, 4), bool)
        with self.assertRaises(ValueError):
            suggestions(flat, np.full(flat.shape, np.nan), flat)

    def test_ct_rescreen(self):
        r, c = np.indices((8, 9))
        p = np.stack((25.+c*20., 25.+r*20., np.full_like(r, 33)), axis=2)
        data = np.full((68, 200, 220), 41, dtype=np.uint8)
        data[31:36] = 170
        fixed = ((r == 0) | (r == 7)) & ((c == 0) | (c == 8))
        ok = np.ones_like(fixed)
        ok[3, 5] = False
        loc = np.array([[2, 2]])
        query = p[2, 2][None]+[0., 0., 1.5]
        for level in (0, 2):
            revised, valid, marked, records = revise(data, p, p, ok, fixed, loc, query, limit=level)
            self.assertTrue(records)
            self.assertTrue(valid[2, 2])
            self.assertTrue(marked[2, 2])
            self.assertFalse(valid[3, 5])
            np.testing.assert_array_equal(revised[2, 2], query[0])
        data[:, :, 75] = 0
        _, valid, _, _ = revise(data, p, p, ok, fixed, loc, query)
        self.assertFalse(quadrilaterals(valid)[1:3, 2].all())
        data[:] = 0
        _, valid, _, _ = revise(data, p, p, ok, fixed, loc, query)
        self.assertFalse(valid.any())


if __name__ == "__main__":
    unittest.main()
