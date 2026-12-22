# SPDX-License-Identifier: MIT
import unittest, tempfile, json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import ink_window as w


class TestWindow(unittest.TestCase):
    def test_middle(self):
        obj = SimpleNamespace(starts=np.array([[0, 0, 0], [192, 0, 0]]), at=lambda p: p[..., 0])
        self.assertAlmostEqual(w.middle(obj), 223.5)
        self.assertEqual(len(set(w.OFFSETS)), 21)

    def test_layout(self):
        ok = np.ones((122, 131), bool)
        ok[20:40, 70:90] = False
        a = np.full(ok.shape, 0.6, "f")
        self.assertLess(w.contrast(a, ok), 1e-8)
        a[25:95, 50:60] = 0.8
        self.assertGreater(w.contrast(a, ok), 1.0)

    def test_selection(self):
        with tempfile.TemporaryDirectory() as root:
            for d in w.OFFSETS:
                rec = dict(offset=d, boxes=0.5, rank_score=0, contrast=0.01)
                if d in (0, -6, 6, -12):
                    rec.update(
                        rank_score={0: 0.2, -6: 0.6, 6: 0.6, -12: 0.1}[d], boxes=1 if d == 0 else 0.5
                    )
                    q = np.zeros((4, 4, 3))
                    q[..., 0] = {0: 10, -6: 20, 6: 22, -12: 30}[d]
                    scores = dict(sheet=q, valid=np.ones((7, 7), bool), prob=np.ones((7, 7), "f"))
                else:
                    rec["failure"] = "No quad"
                    scores = {}
                np.savez(Path(root) / f"level-{d}.npz", record=json.dumps(rec), **scores)
            v = w.select(root)
            self.assertEqual(v["shortlist"], [-6, 0, -12])
            self.assertEqual(v["order"], [-6, 6, 0, -12])
            self.assertEqual(v["controls"]["boxes"], 0)
            self.assertEqual(v["controls"]["central"], 0)


if __name__ == "__main__":
    unittest.main()
