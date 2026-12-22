"""Synthetic checks. Run: python -m unittest recto.axisfree.test_rays"""

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from recto.axisfree.constraints import steps
from recto.axisfree.field import Field
from recto.axisfree.order import windings
from recto.axisfree.rays import SLIDE, pairs, paths, usable, write
from recto.axisfree.run import run
from recto.axisfree.sample import roll
from recto.axisfree.test_axisfree import tile


class LongCounts(unittest.TestCase):
    def test_counts_on_a_spiral(self):
        """One sheet goes round many times. A path must not slide from one of its windings to the next."""
        pitch, shape = 14, (96, 400, 400)
        with tempfile.TemporaryDirectory() as folder:
            field = Field([tile(folder, roll(shape, pitch))])
            sheets = run(field)
            number, _ = windings(sheets)
            outward, trust = steps(sheets, number, field)
        point = sheets.patches.point
        trust[np.random.default_rng(1).random(len(trust)) < 0.5] = 0  # half of the steps are not trusted
        first, last, apart = pairs(*paths(point, sheets.patches.normal, sheets.label, sheets.turn, outward, trust)).T
        self.assertGreater(len(apart), 300)
        self.assertGreater(apart.max(), 8)
        y, x = point[:, 1] - 500 - shape[1] / 2, point[:, 2] - 700 - shape[2] / 2
        turn = np.hypot(y, x) / pitch
        angle = np.arctan2(y, x) / (2 * np.pi)
        between = angle[last] - angle[first]
        true = turn[last] - turn[first] - (between - np.round(between))  # windings of the spiral, whatever the angle
        self.assertGreater(np.mean(np.abs(true - apart) < 0.4), 0.999)

    def test_slides(self):
        """Only to the same winding of the same sheet, and not too far."""
        point = np.array([[0, 0, 0], [0, 0, 30], [0, 10, 30], [0, 20, 30], [0, 30, 30], [0, 0, 60 + SLIDE], [0, 5, 0]])
        label = np.array([0, 0, 1, 2, 3, 0, 0])
        turn = np.array([0, 0, 0, 0, 0, 0, 1.0])
        outward = np.array([-1, 2, 3, 4, -1, -1, -1])
        normal = np.tile([0.0, 0, 1], (7, 1))
        rows, turned = paths(point.astype(float), normal, label, turn, outward, np.ones(7))
        start = {int(point[k, 2]): rows[:, i] for i, k in enumerate(rows[0]) if label[k] == 0 and turn[k] == 0}
        self.assertEqual(start[0][:4].tolist(), [0, 2, 3, 4])  # by way of patch 1
        self.assertEqual(start[60 + int(SLIDE)][1], -1)  # too far
        lone = [rows[1, i] for i, k in enumerate(rows[0]) if k == 6]
        self.assertEqual(lone, [-1])  # another winding of the same sheet
        self.assertEqual(sorted(map(tuple, pairs(rows, turned))), [(0, 4, 3)])

    def test_a_path_that_contradicts_a_sheet(self):
        """0 to 3 lead round in a ring. 4 to 7 count three windings, but the sheet of 4 and 7 has gone round once."""
        point = np.stack([np.zeros(12), np.zeros(12), 1000.0 * np.arange(12)], 1)
        label, turn = np.array([0, 1, 2, 3, 4, 5, 6, 4, 8, 9, 10, 8]), np.zeros(12)
        turn[7], turn[11] = 1, 3
        outward = np.array([1, 2, 3, 0, 5, 6, 7, -1, 9, 10, 11, -1])
        rows, _ = paths(point, np.tile([0.0, 0, 1], (12, 1)), label, turn, outward, np.ones(12))
        long = rows[:, (rows >= 0).sum(0) > 3]
        self.assertEqual(long[:4].T.tolist(), [[8, 9, 10, 11]])

    def test_what_the_fitter_can_use(self):
        centre = np.array([[0, 0, 0], [100, 0, 0.0]])
        start = np.array([[5, 0, 50], [5, 0, 80], [5, 0, 50], [5, 0, 10.0]])
        end = np.array([[5, 0, 90], [5, 0, 50], [5, 0, -90], [5, 0, 60.0]])
        self.assertEqual(usable(start, end, centre, core=20).tolist(), [True, False, False, False])

    def test_store(self):
        """The pairs come back from the files the way the fitter reads them."""
        start, end = np.array([[1, 2, 3], [4, 5, 6.0]]), np.array([[1, 2, 53], [4, 45, 36.0]])
        with tempfile.TemporaryDirectory() as folder:
            store = Path(folder) / "store"
            write(store, [(start, end, np.array([3, 7])), (end, start, np.array([4, 5]))])
            manifest = json.loads((store / "manifest.json").read_text())
            claimed = manifest.pop("fingerprint")
            text = json.dumps(manifest, sort_keys=True, separators=(",", ":"))
            self.assertEqual(claimed, hashlib.sha256(text.encode()).hexdigest())
            self.assertEqual((manifest["num_rays"], manifest["num_crossings"]), (4, 16))
            shard = manifest["shards"][0]
            read = {k: np.load(store / shard["name"] / v["file"]) for k, v in shard["arrays"].items()}
        offset, place, level = (read[k] for k in ("crossing_offsets", "crossing_t", "crossing_level"))
        self.assertEqual((np.diff(offset) - 1).tolist(), [3, 3])  # the only pair three places apart is start and end
        for i in range(2):
            at = read["ray_origin_zyx"][i] + place[offset[i] : offset[i + 1], None] * read["ray_step_zyx"][i]
            np.testing.assert_allclose(at[[0, 3]], [start[i], end[i]], atol=1e-4)
            self.assertEqual(level[offset[i + 1] - 1] - level[offset[i]], (3, 7)[i])


if __name__ == "__main__":
    unittest.main()
