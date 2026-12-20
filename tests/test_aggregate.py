"""Deterministic tests of paired coverage and conditional precision."""

import json
import unittest

import numpy as np

from bench.aggregate import _resampled_means, _unique_pairs, evaluate, markdown


def _row(coverage, predicted=1, matched=1, distant=0):
    return {
        "coverage": coverage, "early": coverage, "late": coverage,
        "within": coverage, "missed": 1 - coverage, "bad": 0,
        "quads": predicted, "steps": 12 if predicted else 2,
        "predicted": predicted, "reverse": matched, "off": distant,
    }


def _start(scroll, x=10):
    return {"scroll": scroll, "seed": [[x, 50, 50]] * 7}


class TestAggregate(unittest.TestCase):
    def setUp(self):
        self.starts = {"a": _start("A"), "b": _start("A"), "c": _start("B")}
        self.results = {k: {"villa": _row(0.)} for k in self.starts}
        self.new = {"a": _row(0., 0, 0), "b": _row(1., 10, 10), "c": _row(.25, 2, 1, 1)}

    def run_candidate(self):
        return evaluate(self.starts, self.results, candidate=self.new, name="trial", draws=1024)

    def test_equal_scroll_not_equal_start(self):
        report = self.run_candidate()
        overall = report["summary"]["trial"]
        self.assertAlmostEqual(overall["coverage"], (.5 + .25) / 2)
        self.assertEqual(overall["usable"], 2)
        self.assertEqual(overall["starts"], 3)
        self.assertEqual(overall["full_steps"], 2)
        self.assertEqual(overall["reverse"], .75)
        self.assertEqual(overall["off"], .25)
        self.assertEqual(overall["pooled_reverse"], 11/12)
        self.assertEqual(overall["pooled_off"], 1/12)
        self.assertEqual(overall["shared"], {"n": 2, "villa": 1., "candidate": .75})
        self.assertEqual(report["comparisons"]["villa"]["minimum"], .25)
        self.assertIn("2/3", markdown(report))
        json.dumps(report, allow_nan=False)

    def test_resampling_by_start_or_cube(self):
        # A has two starts in one cube, B one start in another scroll.
        # A start draw can yield two zeros, two ones, or one of each.
        report = self.run_candidate()
        gain = report["gains"]["trial"]
        self.assertEqual(gain["patch"], [.125, .625])
        self.assertEqual(gain["block"], [.375, .375])
        self.assertEqual(report["blocks"], [1, 1])
        self.starts["b"] = _start("A", 1024)
        report = self.run_candidate()
        self.assertEqual(report["blocks"], [2, 1])
        self.assertEqual(report["gains"]["trial"]["block"], [.125, .625])

    def test_spatial_weights_count_every_member(self):
        # Two blocks of sizes 2 and 1, with constant values 0 and 1.
        # Selecting both blocks once gives 1/3, not 1/2.
        values = np.array([[0.], [0.], [1.]])
        groups = np.array([0, 0, 1])
        samples = _resampled_means([(values, groups)], 256, spatial=True)
        np.testing.assert_array_equal(np.unique(samples), [0., 1/3, 1.])

    def test_all_contrasts_use_the_same_draws(self):
        for key, row in self.new.items():
            self.results[key]["refit"] = row
            self.results[key]["accepted"] = row
        report = self.run_candidate()
        self.assertEqual(set(report["comparisons"]), {"villa", "accepted", "refit"})
        for baseline in ("refit", "accepted"):
            delta = report["comparisons"][baseline]
            self.assertEqual(delta["change"], 0.)
            self.assertEqual(delta["patch"], [0., 0.])
            self.assertEqual(delta["block"], [0., 0.])
        self.assertEqual(report["vs_refit"]["common"]["refit"], .75)
        self.assertFalse(report["checks"]["distant"])
        self.assertFalse(report["checks"]["refit_gain"])

    def test_undefined_precision_does_not_remove_a_scroll(self):
        self.new["c"] = _row(0., 0, 0)
        report = self.run_candidate()
        s = report["summary"]["trial"]
        self.assertEqual(s["coverage"], .25)
        self.assertIsNone(s["reverse"])
        self.assertIsNone(s["shared"]["candidate"])
        self.assertEqual(s["pooled_reverse"], 1.)
        self.assertIn("—", markdown(report))
        self.new["b"] = _row(0., 0, 0)
        empty = self.run_candidate()
        self.assertIsNone(empty["summary"]["trial"]["pooled_off"])
        json.dumps(empty, allow_nan=False)

    def test_incomplete_or_duplicate_data(self):
        with self.assertRaises(ValueError):
            json.loads('{"a": 0, "a": 1}', object_pairs_hook=_unique_pairs)
        with self.assertRaises(ValueError):
            evaluate(self.starts, self.results, candidate=self.new, name="villa")
        for key in ("d", "a"):
            invalid = dict(self.new)
            if key in invalid:
                del invalid[key]
            else:
                invalid[key] = _row(.1)
            with self.assertRaises(ValueError):
                evaluate(self.starts, self.results, candidate=invalid)
        del self.results["b"]["villa"]
        with self.assertRaises(ValueError):
            self.run_candidate()

    def test_invalid_rate_or_face_count(self):
        for field, value in (("coverage", float("nan")), ("steps", -1),
                             ("off", 2), ("reverse", 12), ("predicted", True)):
            with self.subTest(field=field):
                invalid = dict(self.new)
                invalid["b"] = dict(self.new["b"], **{field: value})
                with self.assertRaises(ValueError):
                    evaluate(self.starts, self.results, candidate=invalid)

    def test_input_order_is_irrelevant(self):
        reference = self.run_candidate()
        self.starts = dict(reversed(self.starts.items()))
        self.results = dict(reversed(self.results.items()))
        self.new = dict(reversed(self.new.items()))
        self.assertEqual(reference, self.run_candidate())


if __name__ == "__main__":
    unittest.main()
