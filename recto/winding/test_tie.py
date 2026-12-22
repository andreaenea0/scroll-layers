# SPDX-License-Identifier: MIT
"""Cross a seam, preserve fractional pins, check VC3D coordinates and reject gaps."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from . import ink_tie as tie, ink_span as span


def sheets():
    y = np.arange(32, dtype="f") * 8 + 3.5
    def make(x0):
        m = np.zeros((32, 32, 32, 3), "f")
        m[..., 1] = 1
        m[..., 2] = -(y + x0 - 224) * 0.002
        return dict(normal=span.unit(m), axis=np.array([0, 1, 0]))
    return [make(0), make(192)]


class TestTie(unittest.TestCase):
    def test_overlap(self):
        obj = span.Span([[6208, 3200, 1050], [6208, 3200, 1242]], sheets())
        z = np.array([128.4, 33.25, 202.125, 35, 202])
        x = np.array([224.2, 40.7, 402, 402.3, 40])
        points = np.column_stack((z, 110.2 + 0.001 * (x - 224)**2, x))
        for direct in (True, False):
            for count in (1, 2, 3, 5):
                p = points[:count]
                mesh = tie.solve(obj, p, direct=direct)
                error = tie.residual(mesh, tie.chart(obj, p)[1], p)
                self.assertLess(float(error.max()), 0.001)
                self.assertEqual(span.describe(mesh)["components"], 1)
        with self.assertRaises(ValueError):
            tie.solve(obj, np.repeat(points[:1], 2, 0))
        with self.assertRaises(ValueError):
            tie.solve(obj, [[1, 2, 3]])

    def test_missing_tile(self):
        obj = span.Span([[0, 0, 0], [0, 0, 384]], sheets())
        with self.assertRaisesRegex(ValueError, "connected"):
            tie.solve(obj, [[134, 125, 75], [160, 136, 510]], direct=True)

    def test_input(self):
        with TemporaryDirectory() as root:
            file = Path(root) / "points.json"
            doc = dict(vc_pointcollections_json_version="1",
                       coordinates=dict(scale_factor=0.5, volume_uuid="scan42"),
                       collections={"one": {"points": {"a": {"p": [36.25, 72.5, 68]},
                                                        "b": {"p": [175.5, 52.125, 47]}}}})
            file.write_text(json.dumps(doc))
            xyz, uid = tie.collection(file, root, "scan42", None)
            self.assertEqual(uid, "scan42")
            np.testing.assert_allclose(xyz, [[72.5, 145, 136], [351, 104.25, 94]])
            _, count = tie.cover([256, 256, 448], xyz[:, ::-1])
            np.testing.assert_array_equal(count, [1, 1, 2])
            with self.assertRaises(ValueError):
                tie.collection(file, root, "other", None)
            with self.assertRaises(ValueError):
                tie.collection(file, root, "scan42", 2)


if __name__ == "__main__":
    unittest.main()
