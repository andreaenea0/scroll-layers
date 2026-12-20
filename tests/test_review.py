import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from scroll_layers.points import read_collections
from scroll_layers.review import markers, priority, rank


class TestQueue(unittest.TestCase):
    def setUp(self):
        y, x = np.indices((7, 8))
        self.p = np.stack((20*x+10., 20*y+10., x*0.+100.), axis=-1)
        self.risk = 10.*y+x
        self.ok = np.ones_like(x, bool)

    def test_partial_tiles(self):
        q = rank(self.p, self.ok, self.risk)
        self.assertEqual(len(q), 6)
        self.assertEqual(sum(site["faces"] for site in q), 42)
        self.assertEqual(q[0]["rows"], [3, 6])
        self.assertEqual(q[0]["cols"], [6, 7])
        self.assertEqual(q[0]["risk"], 51.5)
        for site in q:
            self.assertTrue(self.ok[site["row"], site["col"]])

    def test_gaps_and_empty(self):
        self.ok[2:, 3:] = False
        self.p[~self.ok] = -1.
        q = rank(self.p, self.ok, self.risk)
        self.assertTrue(all(self.ok[t["row"], t["col"]] for t in q))
        self.assertTrue(all(t["faces"] for t in q))
        self.assertEqual(rank(self.p, self.ok & False, self.risk), [])
        with self.assertRaises(ValueError):
            markers([])

    def test_round_trip(self):
        q = rank(self.p, self.ok, self.risk)
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp)/"spots.json"
            file.write_text(json.dumps(markers(q)))
            doc = read_collections(file)
            self.assertEqual(len(next(iter(doc.values()))["points"]), 2)
        for n in (0, 101, 2.5):
            with self.assertRaises(ValueError):
                markers(q, n)

    def test_tied_and_disputed(self):
        z = self.risk*0.
        q = rank(self.p, self.ok, z)
        self.assertEqual(q[0]["rows"], [0, 3])
        self.assertEqual(q[0]["cols"], [0, 3])
        base = priority(self.p, self.p, self.p, self.p, z)
        np.testing.assert_allclose(base, 0., atol=1e-8)
        bad = self.p.copy()
        bad[3:, :, 2] += 18.
        risk = priority(self.p, self.p, self.p, bad, z)
        self.assertGreater(risk[-1, -1], 2.)
        self.assertEqual(rank(self.p, self.ok, risk)[0]["rows"], [3, 6])


if __name__ == "__main__":
    unittest.main()
