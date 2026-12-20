"""Small offline tests. The only invocation of trace() uses synthetic CT."""

import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from . import predict, score
from .common import HERE, PINS, cached, digest
from .score import compare, native_summary, paris_case, paris_summary, score_slots, straight
from .sections import edge_crossings, load_patch, paired_candidates, sequences
from .sources import ORIGIN, grid, prompt_bytes, starter


def fixture(sign=1):
    seed = ORIGIN + np.array([[60*i, 8, 24 if sign > 0 else 240] for i in range(7)])
    site = dict(seed=seed.tolist(), advance=[[0, 0, 2*sign]]*7, instance=9)
    coarse = straight(seed, site["advance"])
    fine = np.zeros((13, 37, 3))
    fine[:, ::2] = coarse
    fine[:, 1::2] = (coarse[:, 1:] + coarse[:, :-1])/2
    seg = np.zeros((256, 20, 361), dtype=np.uint16)
    seg[:, 8] = 9
    seg[:, 10] = 5
    return seg, site, dict(xyz=fine, valid=np.ones((13, 37), bool),
                           straight_xyz=coarse, straight_valid=np.ones((13, 19), bool))


class Review(unittest.TestCase):
    def test_six_categories_and_signs(self):
        for sign in (-1, 1):
            seg, site, pred = fixture(sign)
            xyz, ok = pred["xyz"], pred["valid"]
            def check(tag, xyz=xyz, ok=ok):
                rec = score_slots(seg, site, xyz, ok)
                self.assertEqual(rec["counts"][tag], 84)
                self.assertEqual(rec["target_fraction"], float(tag == "target"))
            check("target")
            check("other", xyz + [0, 2, 0])
            check("background", xyz + [0, 1, 0])
            check("outside", xyz - [0, 25, 0])
            check("short", np.broadcast_to(xyz[:1], xyz.shape))
            check("missing", xyz, ~ok)

    def test_shared_edge_and_invalid_neighbors(self):
        seg, site, pred = fixture()
        xyz, ok = pred["xyz"], pred["valid"]
        xyz[:, 1::2, 1] += 2
        # First slot lies at (row 4, col 5). Any of its 6 corners must veto it.
        for r in (4, 5):
            for j in (4, 5, 6):
                mask = ok.copy()
                mask[r, j] = False
                slots = score_slots(seg, site, xyz, mask)
                self.assertEqual(slots["category"][0], "missing")
        ok[4, 5] = False
        rec = paris_case(seg, site, pred)
        self.assertEqual(rec["trace"]["counts"]["other"], 83)
        self.assertEqual(rec["pitch20"]["counts"]["target"], 84)
        self.assertEqual(rec["pitch20_same_support"]["counts"]["target"], 83)
        trans = paris_summary({"one": rec})["straight_to_trace"]["target"]
        self.assertEqual((trans["other"], trans["missing"]), (83, 1))

    def test_native_plane(self):
        _, _, pred = fixture()
        z, x = np.indices((23, 23))*20
        tile = pred["xyz"][0, 0] + np.stack((x-40, z*0, z-20), axis=-1)
        seed, direction = starter(tile)
        np.testing.assert_array_equal(seed, pred["xyz"][0, ::6])
        np.testing.assert_array_equal(direction, [[0, 0, 2]]*7)
        site = dict(heading=0, row=10, lo=20, hi=221, scroll="test")
        args = ("native", {"s": site}, {"s": grid(tile)}, {"s": pred})
        results = score.measure(*args)["cases"]["s"]
        self.assertEqual(results["trace"]["coverage"], 1.)
        self.assertEqual(results["trace"]["predicted"], 168)
        self.assertEqual(results["pitch20"]["predicted"], 84)
        pred["valid"][:] = False
        summary = score.measure(*args)["summary"]["test"]["trace"]
        self.assertEqual(summary["coverage"], 0.)
        self.assertIsNone(summary["off_fraction"])

    def test_same_slices(self):
        for sign in (-1, 1):
            seg, site, pred = fixture(sign)
            seg[:, 8], seg[:, 10] = 5, 9
            pred["xyz"][:, 1::2, 1] += 2
            case = paris_case(seg, site, pred)
            args = (seg, {"s": site}, {"s": pred}, {"s": case})
            records = sequences(*args, "straight")
            pair = next(paired_candidates(*args, records))
            self.assertEqual(pair["labels"], [5]*5)
            self.assertEqual(pair["trace_labels"], [9]*5)
            np.testing.assert_array_equal(np.diff(np.array(pair["trace_xyz"])[:, 2]), [sign]*4)
            edge = pred["xyz"][4:6, 5]
            self.assertIsNone(edge_crossings(edge, seg, -sign))
            self.assertIsNone(edge_crossings(edge, seg, sign, edge[0, 2]))
            z = np.arange(128, dtype=np.uint8)[:, None, None]
            block = np.broadcast_to(z, (128, 128, 128))
            hashes = {f"{i}/{j}/{k}": True for i in range(13, 16)
                      for j in (15, 16) for k in (31, 32)}
            scan = SimpleNamespace(block=lambda _: block, hashes=hashes)
            ct, _, _ = load_patch(seg, pair, scan, radius=6)
            self.assertEqual(ct[:, 0, 0].tolist(), [p[2]%128 for p in pair["xyz"]])

    def test_cache_integrity(self):
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "missing"
            args = file, "https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/test"
            with self.assertRaises(FileNotFoundError):
                cached(*args, digest(b"x"), 10, False)
            file.write_bytes(b"y")
            with self.assertRaises(ValueError):
                cached(*args, digest(b"x"), 10, False)

    def test_prediction_boundary(self):
        # A flat simulated sheet with a Gaussian intensity profile in Y.
        _, site, _ = fixture()
        site["volume_url"] = "mock"
        raw = prompt_bytes({"sample": site})
        self.assertNotIn(b"instance", raw)
        image = 20 + 150*np.exp(-((np.arange(64)-32)/3.)**2)
        volume = np.broadcast_to(image[None, :, None], (300, 64, 420)).astype(np.uint8)
        clip = SimpleNamespace(image=volume, origin=ORIGIN-[30, 24, 0])
        with tempfile.TemporaryDirectory() as tmp, patch.dict(PINS, paris=digest(raw)):
            root = Path(tmp)
            (root / "prompts.json").write_bytes(raw)
            with patch.object(predict, "PublicScan") as scans:
                scans.return_value.window.return_value = clip
                predict.predict("paris", root, False)
            result = score.read_predictions("paris", root)["sample"]
            self.assertEqual(result["valid"].shape, (13, 37))
            self.assertTrue(result["valid"][5].any())
            (root / "predictions" / "sample.npz").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "digest"):
                score.read_predictions("paris", root)

    def test_published_totals(self):
        native = json.loads((HERE / "native.json").read_bytes())
        self.assertEqual(len(native["cases"]), 24)
        compare(native_summary(native["cases"]), native["summary"])
        paris = json.loads((HERE / "paris.json").read_bytes())
        self.assertEqual(len(paris["cases"]), 6)
        for method in score.METHODS:
            counts = {t: sum(row[method]["counts"][t] for row in paris["cases"].values())
                      for t in score.TAGS}
            self.assertEqual(sum(counts.values()), 504)
            compare(counts, paris["summary"][method]["counts"])


if __name__ == "__main__":
    unittest.main()
