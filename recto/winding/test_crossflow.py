# SPDX-License-Identifier: MIT
"""Check integrals, exports of graph geometry, missing support and a curved CT."""
import unittest
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tifffile

import cv2
import numpy as np

from recto.winding import crossflow as method
from recto.winding import crossflow_1203 as trial
from recto.winding import folio_transfer as old


def height(x, z):
    return 88 + 11 * np.sin(np.pi * (z - 40) / 144) + 3 * np.cos(np.pi * x / 120)


class Scan:
    shape = (232, 224, 328)

    def __getitem__(self, key):
        z, y, x = np.ogrid[key]
        q = 115 + 55 * np.cos((y - height(x, z)) * (2 * np.pi / 32))
        return q.astype("u1")


class Check(unittest.TestCase):
    def test_curved(self):
        cv2.setNumThreads(1)
        x = np.array([40, 100, 160, 220, 280])
        z = np.array([40, 184])
        trace = height(x[None], z[:, None])
        grids, info = method.reconstruct(Scan(), x, z, [trace, trace + 32], [0, 0, 328, 224])
        a = grids[0]
        self.assertEqual(info["layers"][0]["omitted_vertices"], 0)
        self.assertLess(info["layers"][0]["maximum_mark_error"], 0.0001)
        self.assertTrue(info["order_before_mask"][0]["strict"])
        target = height(a[..., 0], a[..., 2])
        self.assertLess(np.abs(a[..., 1] - target).mean(), 2.5)
        self.assertEqual(info["layers"][0]["before_mask"]["opposing_triangles"], 0)

        with TemporaryDirectory() as td:
            out = Path(td) / "sheet.tifxyz"
            method.export(out, a, "sample")
            meta = json.loads((out / "meta.json").read_text())
            self.assertEqual(meta["coordinates"]["volume_uuid"], "sample")
            for j, name in enumerate("xyz"):
                np.testing.assert_array_equal(tifffile.imread(out / (name + ".tif")), a[..., j])

    def test_closure(self):
        x = np.array([0, 7, 21])
        slopes = np.broadcast_to(np.linspace(-1, 1, 22), (2, 22))
        points = np.array([[10, 4, 15], [20, 14, 25]])
        out = method.across(slopes, x, points)
        np.testing.assert_allclose(out[:, x], points)
        np.testing.assert_allclose(out[1] - out[0], 10)

    def test_missing_segment(self):
        q = np.stack([old.X, np.full(len(old.X), 95), np.zeros(len(old.X))], -1)[None]
        pred = q.copy()
        pred[0, :97] = -1
        e = trial.errors(q, pred)
        self.assertTrue(np.isinf(e[0, :97]).all())
        self.assertTrue((e[0, 97:] == 0).all())
        metrics = trial.summarize(e, np.ones_like(e, bool))
        self.assertEqual(metrics["n"], len(old.X))
        self.assertEqual(metrics["unmatched"], 97)
        self.assertEqual(metrics["hits"], [len(old.X) - 97] * 3)


if __name__ == "__main__":
    unittest.main()
