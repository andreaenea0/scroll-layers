# SPDX-License-Identifier: MIT
import unittest, json, tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import ink_choose as c


class Choose(unittest.TestCase):
    def setUp(self):
        self.obj = SimpleNamespace(
            base=np.array([100, 200, 30]), center=np.zeros(3), ax=np.eye(3), shift=np.array([2, 2])
        )
        ij = np.moveaxis(np.indices((3, 3)), 0, -1) * 2.0 - 2
        self.sheet = np.dstack((ij, ij[..., 0] * ij[..., 1]))

    def test_distance(self):
        marks = np.array([[0.5, -1.3, 1.35], [2, 2, 4.0], [-2, -2, 7.0], [3, 0, 1.0]])
        v = c.residual(self.obj, self.sheet, marks)
        np.testing.assert_allclose(v, [2.0, 0.0, 3.0, np.inf])
        self.sheet[0, 0] = np.nan
        self.assertTrue(np.isinf(c.residual(self.obj, self.sheet, marks)[2]))

    def test_selection(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            c.save_camera(p, self.obj, "sample")
            obj, uid = c.scene(p)
            self.assertEqual(uid, "sample")
            for z in c.window.OFFSETS:
                rec = dict(offset=z, boxes=1.0, rank_score=(10.0 if z == 6 else 1.0))
                np.savez(p / f"level-{z}.npz", record=json.dumps(rec), sheet=self.sheet + [0, 0, z])
            a, b, d = c.choose(p, obj, [[0, 0, 0], [0, 0, 70], [0, 0, -69]])
            self.assertEqual(
                [a[x] for x in ["selected", "nearest", "layout", "free", "distance"]], [6, 0, 0, 6, 6]
            )
            self.assertIsNone(b["selected"])
            self.assertEqual(b["free"], 6)
            self.assertEqual(d["selected"], -60)
            self.assertEqual(a, c.choose(p, obj, [[0, 0, 0]])[0])
