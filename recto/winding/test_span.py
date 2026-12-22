# SPDX-License-Identifier: MIT
"""Two overlapping views of a real-valued synthetic layer, no model weights."""
import unittest
import numpy as np
from .ink_span import Span, describe, tile, read
from .ink_first import measure


class TestSpan(unittest.TestCase):
    def test_two_tiles(self):
        z, y, x = np.ogrid[:256, :256, :448]
        # Equidistant fine sheets give an exact common normal along Y.
        scan = np.broadcast_to(np.where(y % 20 < 11, 177, 14).astype("u1"), (256, 256, 448))
        offset = np.array([2024, 2016, 384])
        org = offset + np.array([[0, 0, 0], [0, 0, 192]])

        def get(start):
            k = start[2] - offset[2]
            return scan[:, :, k:k + 256]

        records = [tile(get(start)) for start in org]
        for k, rec in enumerate(records):
            rec["point"] = np.array([[128, 125, 128], [112, 125, 104], [140, 105, 120]])
            rec["vote"] = np.array([0.85, 0.9, 0.24])
        panel = Span(org, records)
        points = np.column_stack([np.full(370, 124), np.full(370, 125), np.arange(40, 410)])
        for grid in (panel.mesh(point=points[204]), panel.mesh(panel.modes()[0])):
            info = describe(grid)
            self.assertEqual(info["components"], 1)
            self.assertGreater(info["area_voxels2"], 86000)
            raw, ok = panel.cut(grid, get)
            self.assertTrue((raw[..., 9][ok] == 177).all())
            self.assertTrue((raw[..., 9][~ok] == 0).all())
            prob = read(raw, ok, lambda x, m: 0.75 * m.astype("f"))
            delta, score = measure(panel, grid, prob, ok, points)
            self.assertLess(float(delta.max()), 1)
            np.testing.assert_allclose(score, 0.75)

    def test_missing_support(self):
        rec = dict(normal=np.broadcast_to([0, 1, 0], (32, 32, 32, 3)), axis=np.array([0, 1, 0]))
        panel = Span([[0, 0, 0], [0, 0, 384]], [rec, rec])
        q = panel.mesh(point=np.array([128, 128, 100]))
        self.assertLess(np.nanmax(q[..., 2]), 256)
        with self.assertRaises(ValueError):
            panel.mesh(point=np.array([128, 128, 312]))


if __name__ == "__main__":
    unittest.main()
