"""Analytic solutions, fold rejection, inverse mapping and objective checks."""

import unittest

import numpy as np

from . import paper, relax


class PaperTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        paper.build()

    def test_sheared_plane(self):
        i, j = np.indices((17, 23), dtype=float)
        p = np.stack((50 + 2 * j + 0.45 * i, 70 + 2.2 * i, 80 + 0.1 * i - 0.3 * j), axis=-1)
        n = paper.normals(p)
        uv, _ = paper.face_fit(p, paper.affine(p))
        self.assertLess(paper.strain(p, uv)["rms_log"], 5.0e-8)
        q, m, ok, err = paper.sample_map(p, n, uv)
        self.assertLess(err, 1.0e-9)
        self.assertTrue(np.all(q[~ok] == -1))
        self.assertLess(np.abs((q[ok] - p[0, 0]) @ n[0, 0]).max(), 1.0e-5)
        self.assertLess(np.linalg.norm(m[ok] - n[0, 0], axis=1).max(), 1.0e-6)

    def test_cylinder(self):
        i, j = np.indices((19, 53), dtype=float)
        a = 0.03 * j + 0.0004 * j * j
        p = np.stack((70 + 42 * np.cos(a), 80 + 42 * np.sin(a), 40 + i), axis=-1)
        uv, _ = paper.face_fit(p, paper.affine(p))
        t = paper.strain(p, uv)
        self.assertLess(t["rms_log"], 1.0e-7)
        self.assertAlmostEqual(np.ptp(uv[:, 0, 0]), 0, places=7)
        self.assertAlmostEqual(
            np.ptp(uv[..., 0]), np.linalg.norm(np.diff(p[0], axis=0), axis=1).sum(), places=6
        )

    def test_inverse(self):
        i, j = np.indices((19, 23), dtype=float)
        uv = np.stack((j * 2, i * 2), axis=-1)
        m = paper.invert(uv)
        y, x = np.indices((37, 45), dtype=float)
        np.testing.assert_array_equal(m, np.stack((x, y), axis=-1) * 0.5)
        bad = uv.copy()
        bad[5, 6] = bad[7, 7]
        with self.assertRaises(ValueError):
            paper.invert(bad)
        crossed = uv.copy()
        crossed[[0, 18], -1] = crossed[[18, 0], -1]
        with self.assertRaisesRegex(ValueError, "boundary"):
            paper.invert(crossed)
        z = np.array([[[0], [0]], [[0], [4]]], float)
        # Interpolation must follow the AC diagonal rather than mix four corners.
        np.testing.assert_allclose(
            paper.interpolate(z, np.array([[0.25, 0.25], [0.5, 0.75]])), [[1], [2]]
        )

    def test_guard(self):
        y, x = np.indices((10, 20), dtype=float)
        p = np.stack((50 + x, 50 + y, 8 + x * 0), axis=-1)
        p[6, 3] = -1.0
        with self.assertRaises(ValueError):
            paper.normals(p)
        with self.assertRaises(ValueError):
            paper.invert(np.stack((x, y), axis=-1), pitch=1.0e-8)

    def test_energy(self):
        i, j = np.indices((11, 13), dtype=float)
        p = np.stack((10 + j + 0.05 * i, 20 + i, 30 + np.sin(0.4 * i) * np.cos(0.2 * j)), axis=-1)
        uv = np.ascontiguousarray(paper.affine(p))
        objective = relax.functional(relax.matrices(p))
        e, g = objective(uv)
        stats = paper.strain(p, uv)
        self.assertAlmostEqual(e, stats["symmetric_excess"] * stats["area"], places=9)
        d = np.random.default_rng(42).standard_normal(uv.shape)
        eps = 1.0e-6
        slope = (objective(uv + eps * d)[0] - objective(uv - eps * d)[0]) / (2 * eps)
        self.assertAlmostEqual(slope, (g * d).sum(), places=6)
        fitted, curve = relax.relax(p, uv)
        self.assertTrue((np.diff(curve) <= 0).all())
        self.assertLess(curve[-1], curve[0])
        self.assertLess(paper.strain(p, fitted)["symmetric_excess"], stats["symmetric_excess"])


if __name__ == "__main__":
    unittest.main()
