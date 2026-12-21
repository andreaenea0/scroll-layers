"""Analytic geometry checks for ribbon tracking and point exports."""

import csv
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from .ribbon import track_ct
from .ribbon_span import track_span
from .ribbon_trace import between, coordinates, export, straight


class RibbonTest(unittest.TestCase):
    def test_frame(self):
        z, y, x = np.indices((27, 80, 73))
        ct = (x + z + y).astype("u1")
        a, b = [124, 213, 312], [142, 213, 312]
        strip, marks, grid = straight(ct, a, b, [0.5, 1, 0], (100, 200, 300), 40, 23)
        np.testing.assert_array_equal(strip[4], ct[12, 13:54, 10:57])
        path = np.broadcast_to(marks, (len(grid), 2))
        points = coordinates(grid, path)
        np.testing.assert_allclose(points[0], [a, b])
        np.testing.assert_allclose(points[-1], np.asarray([a, b]) + np.array([0, 40, 0]))
        with self.assertRaises(ValueError):
            straight(ct, a, b, [1, 0, 0], (100, 200, 300), 40, 23)
        with self.assertRaises(ValueError):
            straight(ct, a, b, [0, 1, 0], (100, 200, 300), 80, 23)

    def test_four(self):
        ct = np.full((17, 62, 81), 42, np.uint8)
        ct[:, :, 30:34] = 121
        ct[:, :, 46:50] = 111
        first = np.array([[32, 4, 8], [48, 4, 8]])
        last = np.array([[31, 55, 8], [48, 55, 9]])
        s, a, b, g = between(ct, first, last, radius=30)
        t = track_span(s, a, b)
        np.testing.assert_allclose(coordinates(g, t)[[0, -1]], [first, last])
        np.testing.assert_allclose(t, track_span(s[:, ::-1], b, a)[::-1], atol=2e-5)
        np.testing.assert_allclose(t, track_span(s, a[::-1], b[::-1])[:, ::-1])
        with self.assertRaises(ValueError):
            between(ct, first, last[::-1], radius=30)

    def test_order_and_export(self):
        ct = np.full((17, 62, 81), 42, np.uint8)
        ct[:, :, 30:34] = 121
        ct[:, :, 46:50] = 111
        strip, start, grid = straight(ct, [32, 4, 8], [48, 4, 8], [0, 1, 0], length=51, radius=30)
        path, details = track_ct(strip, start, details=True)
        np.testing.assert_allclose(path[:, ::-1], track_ct(strip, start[::-1]))
        np.testing.assert_allclose(path[0], start)
        self.assertTrue(np.all(np.diff(path, axis=1) >= 1.999))
        self.assertTrue(np.isfinite(details["std"]).all())
        xyz = coordinates(grid, path)
        with tempfile.TemporaryDirectory() as work:
            folder = Path(work) / "case"
            export(folder, xyz, path, details["std"], 4, 4.0)
            collections = json.loads((folder / "review.json").read_text())["collections"]
            self.assertEqual(len(collections), 2)
            for i, c in enumerate(collections.values()):
                ends = list(c["points"].values())
                self.assertEqual(len(ends), 14)
                np.testing.assert_allclose(ends[0]["p"], xyz[0, i] * 4)
                np.testing.assert_allclose(ends[-1]["p"], xyz[-1, i] * 4)
            with (folder / "tracks.csv").open() as f:
                self.assertEqual(len(list(csv.DictReader(f))), 104)
        for invalid in ([30, 31], [60, 66], [np.nan, 42]):
            with self.assertRaises(ValueError):
                track_ct(strip, invalid)


if __name__ == "__main__":
    unittest.main()
