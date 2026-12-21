"""Analytic tests for the one-landmark tool."""

import unittest
from unittest.mock import patch

import numpy as np

from .anchor import anchored, flatfield, pick
from .chart_reader import xy_frame
from .seams import candidates, eligible, join
from .solver import frame
from .sweep import CENTER


class TestAnchor(unittest.TestCase):
    def test_strip(self):
        q = np.full((2, 61), 1800, np.int16)
        p = candidates({1: (4000, q)}, {2: (-96, q + 2)})
        self.assertEqual(len(p), 1)
        self.assertTrue(eligible(p[0]))
        self.assertEqual((p[0]["run"], p[0]["offset"]), (60, 4096))
        self.assertEqual(candidates({1: (4000, q)}, {2: (-96, q + 12)}), [])

    def test_short(self):
        q = np.full((2, 24), 1800, np.int16)
        p = candidates({1: (100, q)}, {2: (100, q)})
        self.assertEqual(len(p), 1)
        self.assertFalse(eligible(p[0]))

    def test_conflict(self):
        data = {(0, 0): 1800, (0, 1): 1804, (192, 2): 1802}
        book = {k: dict(row=0, start=0, shape=(2, 80)) for k in data}

        def part(root, z, i, meta):
            return np.full(meta["shape"], data[z, i], np.int16)

        links = [
            dict(z=0, above=a, below=2, offset=0, pairs=80, jumps=0, folds=0, run=77, bridges=77)
            for a in [0, 1]
        ]
        with patch("recto.winding.seams.part", part):
            tracks, stats, _ = join(None, book, links)
        self.assertEqual(stats["conflict"], 1)
        self.assertEqual(len(tracks), 2)

    def test_missing(self):
        v = np.ones((9, 13), bool)
        v[:, 4] = False
        self.assertFalse(anchored(v, 1, 1)[:, 5:].any())
        self.assertTrue(anchored(v, 1, 7)[:, 5:].all())
        self.assertIsNone(anchored(v, 4, 4))

    def test_seam(self):
        point = np.array([CENTER[0] + 1024, CENTER[1], 386.0])
        book = {
            (z, 0): dict(row=0, start=4096 - 150 if z != 384 else -150, shape=(96, 300))
            for z in [192, 384, 576]
        }

        def part(root, z, i, meta):
            return np.full(meta["shape"], 2048, np.int16)

        links = [
            dict(z=z, above=0, below=0, offset=k, pairs=300, jumps=0, folds=0, run=299, bridges=299)
            for z, k in [(192, 4096), (384, -4096)]
        ]
        with (
            patch("recto.winding.anchor.index", return_value=book),
            patch("recto.winding.anchor.part", part),
        ):
            chart, info = pick(None, point, links)
            self.assertEqual(info["nearest"], 0)
            self.assertEqual(info["components"], 3)
            p, n, ok = xy_frame(chart, point, info["column"])
            self.assertTrue(ok.all())
            self.assertTrue(np.all(n[..., 0] > 0.95))
            self.assertTrue(np.allclose(p[..., 2].mean(), 386.0))
            self.assertEqual(pick(None, point + [9.0, 0.0, 0.0], links), (None, None))

    def test_plane(self):
        y, x = np.indices((128, 128))
        p = np.stack([20.0 + x, 30.0 + y, 50.0 + x * 0.35 + y * 0.17], -1)
        ok = np.ones(y.shape, bool)
        ok[20:40, 70:90] = False
        n = frame(p, ok, 2)
        out, d = flatfield(p, n, ok)
        self.assertLess(float(np.max(abs(out[ok] - p[ok]))), 0.001)
        self.assertGreater(float(np.min((d[ok] * n[ok]).sum(1))), 0.99)


if __name__ == "__main__":
    unittest.main()
