"""Analytical checks of the 439-start evaluation, without CT downloads."""

import unittest

import numpy as np

from bench.metric import Reference, _nearest, orient, score


class TestMetric(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        y, x = np.indices((123, 185))
        plane = np.stack((2*x + 100, 2*y + 100, 0*x + 750), axis=-1)
        cls.grid = plane.swapaxes(0, 1).astype(np.float32)
        cls.site = dict(heading=0, row=1, lo=2, hi=183)
        cls.xyz = plane[1::10, 2::10].astype(np.float32)
        cls.ok = np.ones(cls.xyz.shape[:2], dtype=bool)
        cls.ref = Reference(cls.grid, cls.site)

    def test_exact_plane_and_diagnostics(self):
        scores, info = score(self.grid, self.site, self.xyz, self.ok, diagnostics=True)
        self.assertEqual(scores, dict(coverage=1., within=1., early=1., late=1.,
                                      missed=0., reverse=84, off=0, predicted=84,
                                      bad=0, quads=216, steps=12))
        self.assertEqual(info["distance"].shape, (23, 36))
        self.assertEqual(info["face_rc"].shape, (84, 2))
        np.testing.assert_array_equal(info["face_rc"][[0, -1]], [[4, 2], [9, 15]])
        np.testing.assert_allclose(info["reference_xyz"][0, 0], [144, 126, 750])
        np.testing.assert_allclose(info["distance"], 0, atol=1e-12)
        np.testing.assert_allclose(info["reverse_cosine"], 1.)

    def test_all_orientations(self):
        expected = self.grid.swapaxes(0, 1)
        for heading in range(4):
            grid = np.rot90(self.grid, -heading)
            np.testing.assert_array_equal(orient(grid, heading), expected)
            result = score(grid, dict(self.site, heading=heading), self.xyz, self.ok)
            self.assertEqual(result["coverage"], 1.)

    def test_distance_thresholds(self):
        for shift in (0., 4., 4.01, 7.99, 8., 20.):
            with self.subTest(shift=shift):
                result = self.ref.score(self.xyz + [0., 0., shift], self.ok)
                self.assertEqual(result["coverage"], float(shift <= 4))
                self.assertEqual(result["reverse"], 84 * (shift <= 4))
                self.assertEqual(result["missed"], float(shift >= 8))
                self.assertEqual(result["off"], 84 * (shift >= 8))

    def test_correct_distance_wrong_orientation(self):
        result = self.ref.score(self.xyz[:, ::-1], self.ok)
        self.assertEqual(result["within"], 1.)
        self.assertEqual(result["coverage"], 0.)
        self.assertEqual(result["reverse"], 0)
        self.assertEqual(result["off"], 0)
        self.assertEqual(result["bad"], 0)

    def test_stopped_trace(self):
        # A trace reaching depth 120 covers 80, 88, ..., 120 of 16 depths.
        result = self.ref.score(self.xyz[:7], self.ok[:7])
        self.assertEqual(result["coverage"], 6 / 16)
        self.assertEqual(result["missed"], 10 / 16)
        self.assertEqual(result["early"], 1.)
        self.assertEqual(result["late"], 0.)
        self.assertEqual(result["reverse"], 28)
        self.assertEqual(result["steps"], 6)
        for xyz, ok in [(self.xyz[:1], self.ok[:1]), (self.xyz, ~self.ok)]:
            empty = self.ref.score(xyz, ok)
            self.assertEqual(empty["coverage"], 0.)
            self.assertEqual(empty["missed"], 1.)
            self.assertEqual(empty["predicted"], 0)

    def test_invalid_is_a_hole(self):
        ok = self.ok.copy()
        ok[6, 8] = False
        xyz = self.xyz.copy()
        xyz[~ok] = np.nan
        result = self.ref.score(xyz, ok)
        self.assertEqual(result["quads"], 216 - 4)
        self.assertEqual(result["predicted"], 84 - 4)
        self.assertLess(result["coverage"], 1.)
        self.assertEqual(result["off"], 0)
        with self.assertRaises(ValueError):
            self.ref.score(xyz, self.ok)
        with self.assertRaises(ValueError):
            self.ref.score(self.xyz, self.ok.astype(np.int8))

    def test_tear_and_fold(self):
        torn = self.xyz.copy()
        torn[:, 9:, 0] += 34  # 54 voxel separation invalidates crossing faces.
        self.assertEqual(self.ref.score(torn, self.ok)["quads"], 216 - 12)
        folded = self.xyz.copy()
        folded[6, 8] = folded[7, 9]
        result, info = self.ref.score(folded, self.ok, diagnostics=True)
        self.assertGreater(result["bad"], 0)
        self.assertEqual(len(info["bad_face_rc"]), result["bad"])
        self.assertIn([6, 8], info["bad_face_rc"].tolist())

    def test_slanted_reference(self):
        # Rotating both lattices preserves arc length and all distance tests.
        rot = np.array([[.8, 0., .6], [0., 1., 0.], [-.6, 0., .8]])
        grid = self.grid @ rot.T
        shifted = self.xyz @ rot.T + 3.25 * rot[:, 2]
        _, info = score(grid, self.site, shifted, self.ok, diagnostics=True)
        np.testing.assert_allclose(info["distance"], 3.25, atol=1e-10)
        np.testing.assert_allclose(info["reverse_distance"], 3.25, atol=1e-10)

    def test_nonplanar_bilinear_surface(self):
        # P(u,v) = (u, v, uv). Test a point on the unique interior normal
        # and a point whose minimum is on the boundary v=0.
        face = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 1.]])
        n = np.array([-.7, -.2, 1.])
        points = np.array([[.2, .7, .14] + .03*n, [.35, -.2, 0.]])
        ds, u, v = _nearest(points, np.stack((face, face)))
        np.testing.assert_allclose(ds, [(.03**2)*(n@n), .04], atol=1e-12)
        np.testing.assert_allclose(u, [.2, .35], atol=1e-12)
        np.testing.assert_allclose(v, [.7, 0.], atol=1e-12)


if __name__ == "__main__":
    unittest.main()
