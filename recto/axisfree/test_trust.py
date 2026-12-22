"""Synthetic checks. Run: python -m unittest recto.axisfree.test_trust"""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from recto.axisfree import trust
from recto.axisfree.constraints import split, write_relative
from recto.axisfree.field import Field
from recto.axisfree.graph import Patches
from recto.axisfree.run import run_with_trust
from recto.axisfree.sample import roll
from recto.axisfree.solve import Sheets
from recto.axisfree.test_axisfree import tile

PITCH, STEP = 24, 8


def plane(wide=60, high=60):
    """Index of the patches of a flat sheet along z and x, and its links to the next patch in both directions."""
    z, x = (a.ravel() for a in np.meshgrid(np.arange(high), np.arange(wide), indexing="ij"))
    along, up = np.flatnonzero(x < wide - 1), np.flatnonzero(z < high - 1)
    return z, x, np.r_[along, up], np.r_[along + 1, up + wide]


def build(point, u, v):
    """All patches in one sheet, with intact links."""
    n = len(point)
    none = np.full((n, 2), -1)
    normal = np.tile(np.float32([0, 1, 0]), (n, 1))
    size, side = np.full(n, STEP**2, np.float32), np.ones(n, np.float32)
    p = Patches(point.astype(np.float32), normal, size, side, none, none.astype(np.float32))
    weight = np.full(len(u), trust.INTACT / 2 * STEP)
    return Sheets(p, np.zeros(n, int), np.zeros(n), (u, v, weight)), (u, v, np.zeros(len(u)), weight)


def stack():
    """Two flat sheets that do not touch."""
    z, x, u, v = plane()
    n, first = len(z), np.c_[z, 0 * z, x] * STEP
    sheets, loose = build(np.r_[first, first + [0, PITCH, 0]], np.r_[u, u + n], np.r_[v, v + n])
    return sheets, loose, np.repeat([0, 1], n)


def jump(bridge):
    """A sheet that ends halfway and goes on one pitch higher, tied by a ramp `bridge` patches wide and 4 long."""
    z, x, u, v = plane()
    side = np.digitize(x, [28, 32])  # before, on and after the ramp
    there = (side != 1) | (abs(z - 29.5) < bridge / 2)
    keep = there[u] & there[v]
    place = np.cumsum(there) - 1
    point = np.c_[z * STEP, np.clip((x - 27) / 5, 0, 1) * PITCH, x * STEP][there]
    sheets, loose = build(point, place[u[keep]], place[v[keep]])
    return sheets, loose, side[there]


class Trust(unittest.TestCase):
    def test_spiral_from_tiles(self):
        """Six clean windings stay one piece, apart from the two loose ends."""
        with tempfile.TemporaryDirectory() as folder:
            field = Field([tile(folder, roll((192, 230, 230), 14))])
            sheets, piece, confidence = run_with_trust(field)
        kept = sheets.patches.size[piece == 0].sum() / sheets.patches.size.sum()
        self.assertGreater(kept, 0.9)
        self.assertGreater(np.ptp(sheets.turn[piece == 0]), 4)
        self.assertTrue((confidence[piece >= 0] >= trust.LEVEL - 1e-9).all())

    def test_jump_through_a_neck_is_cut(self):
        sheets, loose, side = jump(bridge=3)
        piece, confidence = trust.certify(sheets, loose, np.ones(len(side)))
        before, after = np.unique(piece[side == 0]), np.unique(piece[side == 2])
        self.assertEqual((len(before), len(after)), (1, 1))
        self.assertNotEqual(before[0], after[0])
        self.assertAlmostEqual(confidence.min(), trust.SAFE[0])

    def test_wide_ramp_is_kept(self):
        sheets, loose, side = jump(bridge=8)
        self.assertEqual(set(trust.certify(sheets, loose, np.ones(len(side)))[0]), {0})

    def test_intact_sheet_stays_whole(self):
        sheets, loose, true = stack()
        u, v, _turn, _weight = loose
        one = (true[u] == 0) & (true[v] == 0)
        piece, _ = trust.certify(sheets, tuple(x[one] for x in loose), np.ones(len(true)))
        self.assertEqual(set(piece[true == 0]), {0})
        self.assertEqual(set(piece[true == 1]), {-1})  # patches without links are too small to keep

    def test_weak_or_touching_places_are_left_out(self):
        sheets, loose, true = stack()
        n = len(true) // 2
        left = sheets.patches.point[:, 2] < 200
        crest = np.where(left & (true == 0), 0.6, 1.0)
        piece, _confidence = trust.certify(sheets, loose, crest)
        weak = (true == 0) & (sheets.patches.point[:, 2] < 100)
        self.assertTrue((piece[weak] == -1).all())
        self.assertTrue((piece[(true == 0) & (sheets.patches.point[:, 2] > 350)] >= 0).all())
        self.assertTrue((piece[true == 1] >= 0).all())
        sheets = Sheets(sheets.patches, true.copy(), sheets.turn, sheets.links)
        near = np.flatnonzero(left[:n])
        u, v, turn, weight = loose
        loose = np.r_[u, near], np.r_[v, near + n], np.r_[turn, 0 * near], np.r_[weight, 0 * near + 1.0]
        piece, _ = trust.certify(sheets, loose, np.ones(len(true)))
        self.assertTrue((piece[sheets.patches.point[:, 2] < 100] == -1).all())
        self.assertTrue((piece[sheets.patches.point[:, 2] > 350] >= 0).all())

    def test_lower_level_keeps_more(self):
        sheets, loose, true = stack()
        crest = 1 - 0.4 * sheets.patches.point[:, 2] / sheets.patches.point[:, 2].max()
        kept = [(trust.certify(sheets, loose, crest, level)[0] >= 0).sum() for level in (0.994, trust.LEVEL, 0.98, 0)]
        self.assertEqual(kept, sorted(kept))
        self.assertLess(kept[0], kept[-1])
        self.assertEqual(kept[-1], len(true))

    def test_a_line_is_cut_where_the_piece_changes(self):
        point = np.stack(np.meshgrid([0.0], [0.0], np.arange(0, 800, 8.0), indexing="ij"), -1).reshape(-1, 3)
        line = np.c_[np.zeros(20), np.zeros(20), np.arange(20) * 40.0]
        piece = np.digitize(point[:, 2], [300, 380]) - 1  # none, then piece 0 on two points, then piece 1
        kept = split(line, point, piece)
        self.assertEqual(len(kept), 1)
        self.assertEqual(kept[0][:, 2].tolist(), line[10:, 2].tolist())
        self.assertEqual(split(line + [0, 9, 0], point, piece), [])  # off the sheet

    def test_a_sure_chain_needs_a_piece_at_every_step(self):
        """Four flat sheets one behind the other: a chain ends where a patch has no piece."""
        point = np.array(
            [(z, y, x) for y in (0, 24, 48, 72) for z in range(4, 100, 8) for x in range(4, 100, 8)], float
        )
        n = len(point) // 4
        behind = np.r_[np.arange(n, 4 * n), np.full(n, -1)]
        facing = np.c_[behind, np.full(4 * n, -1)]
        normal, size = np.tile(np.float32([0, 1, 0]), (4 * n, 1)), np.full(4 * n, 64, np.float32)
        none = np.zeros((4 * n, 2), np.float32)
        label, empty = np.repeat(np.arange(4), n), np.zeros(0, int)
        p = Patches(point.astype(np.float32), normal, size, np.ones(4 * n, np.float32), facing, none)
        sheets = Sheets(p, label, np.zeros(4 * n), (empty, empty, np.zeros(0)))
        with tempfile.TemporaryDirectory() as folder:
            field, out = Field([tile(folder, np.full((104, 104, 104), -5.0))]), Path(folder) / "chains.json"
            for piece, points in ((None, 4), (label, 4), (np.where(label == 3, -1, label), 3), (label * 0 - 1, 0)):
                chains, count = write_relative(out, sheets, -label, field, trusted=0, piece=piece)
                self.assertEqual(count, chains * points)
                self.assertEqual(chains > 0, points > 0)

    def test_command_line(self):
        """Two flat sheets that do not touch keep nearly all their lines, and the other files do not change."""
        shape = (384, 64, 256)
        distance = np.broadcast_to(np.arange(shape[1])[:, None] - 30.0, shape).copy()
        with tempfile.TemporaryDirectory() as folder:
            path, found = tile(folder, distance), []
            for name, more in (("plain", []), ("sure", ["--sure"])):
                out = Path(folder) / name
                command = [sys.executable, "-m", "recto.axisfree", str(out), str(path), "--microns", "9.4", *more]
                subprocess.run(command, check=True, capture_output=True)
                found.append({f.name: f.read_bytes() for f in out.glob("*.json")})
        plain, sure = found
        lines = json.loads(sure.pop("same_winding_sure.json"))["collections"]
        self.assertEqual(json.loads(sure.pop("relative_windings_sure.json"))["collections"], {})
        self.assertEqual(plain, sure)
        kept, whole = (
            sum(len(c["points"]) for c in x.values())
            for x in (lines, json.loads(sure["same_winding.json"])["collections"])
        )
        self.assertGreater(kept, 0.8 * whole)  # some ends stand past the last patch


if __name__ == "__main__":
    unittest.main()
