"""Local shape, signed depth, file format and interpolation checks for drift."""

import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from scipy.ndimage import gaussian_filter1d

from recto.stack.refit import Crop, mesh
from recto.stack.ridge import locate

from .data import save, sha
from .drift import adjust, build, estimate, main, restrict
from .solver import check, inside


class DriftTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        build()

    def setUp(self):
        self.rng = np.random.default_rng(42)
        self.ct = self.rng.integers(1, 255, (90, 129, 130), np.uint8)
        i, j = np.indices((45, 46))
        self.q = np.stack([20 + j, 22 + i, 39 + 2 * np.sin(j / 4)], -1).astype("f4")
        self.q[:4, 15] = -1
        self.v = inside(self.q)
        self.origin = np.array([0, 0, 0])

    def test_sampler(self):
        a, b, d = estimate(self.q, self.ct, self.origin, None)
        self.assertTrue(np.array_equal(self.v, b > 0))
        profiles = Crop(self.ct, self.origin).profiles(self.q[self.v], d[self.v])
        ref = locate(gaussian_filter1d(profiles.astype("f4"), 0.95, axis=1, mode="nearest"))
        # The older sampler stores intermediate values at half precision.
        self.assertLess(float(np.median(np.abs(ref - a[self.v]))), 0.005)
        self.assertLess(float((np.abs(ref - a[self.v]) > 0.05).mean()), 0.01)

    def test_ridge(self):
        q = self.q.copy()
        q[..., 2][self.v] = 38
        self.ct[:] = 15
        self.ct[41:44] = 235
        out, info = adjust(q, self.ct, self.origin, None)
        self.assertTrue(1.0 < np.median(out[..., 2][self.v] - q[..., 2][self.v]) < 4)
        self.assertTrue(np.array_equal(q[~self.v], out[~self.v]))
        self.assertEqual(info["measured"], int(self.v.sum()))
        alt, _ = adjust(q[:, ::-1], self.ct, self.origin, None, flip=True)
        np.testing.assert_allclose(alt[:, ::-1], out, atol=0.0001)

    def test_motion(self):
        a = self.rng.normal(0, 4, self.q.shape)
        z, d, _ = restrict(self.q, a)
        self.assertGreater((d < 1).sum(), 0)
        self.assertFalse(check(z, self.q)[0].any())
        self.assertTrue(np.array_equal(z[~self.v], self.q[~self.v]))
        self.assertTrue(np.array_equal(inside(z), self.v))

    def test_empty_profiles(self):
        out, r = adjust(self.q, self.ct, (1000, 1000, 1000), None)
        self.assertTrue(np.array_equal(out, self.q))
        self.assertEqual(r["measured"], 0)

    def test_inputs(self):
        for ct in (self.ct[:3], self.ct.astype("f4"), self.ct[:, :, ::-1]):
            with self.assertRaises(ValueError):
                estimate(self.q, ct, self.origin, None)
        with self.assertRaises(ValueError):
            estimate(self.q, self.ct, (0, 1), None)
        with self.assertRaises(ValueError):
            estimate(self.q, self.ct, self.origin, (1, 1), flip=True)
        with self.assertRaises(ValueError):
            restrict(self.q, np.zeros_like(self.q) + np.nan)

    def test_files(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            src = root / "input"
            save(src, self.q, [0.5, 0.25], "test")
            path = root / "crop.npy"
            np.save(path, self.ct)
            argv = [
                "drift",
                str(src),
                str(root / "out"),
                "--npy",
                str(path),
                "--origin",
                "0",
                "0",
                "0",
            ]
            with patch.object(sys, "argv", argv), patch("builtins.print"):
                main()
            q, scale, volume = mesh(root / "out" / "drift.tifxyz")
            self.assertEqual(volume, "test")
            self.assertEqual(scale.tolist(), [0.5, 0.25])
            self.assertTrue(np.array_equal(inside(q), self.v))
            receipt = json.loads((root / "out" / "result.json").read_text())
            self.assertEqual(receipt["output_sha256"], sha(q))
            self.assertEqual(receipt["input_sha256"], sha(mesh(src)[0]))


if __name__ == "__main__":
    unittest.main()
