"""Reject partially evaluated external runs and preserve abstentions."""

import json
from pathlib import Path
import unittest

from bench import cohort


EVIDENCE = Path(__file__).resolve().parents[1]/"evidence"


def read(name):
    return json.loads((EVIDENCE/f"external-{name}.json").read_bytes())


def empty(row):
    """A stopped start on which all target queries are missed."""
    return dict.fromkeys(row, 0) | {"missed": 1.}


class TestCohort(unittest.TestCase):
    def setUp(self):
        self.blocks = read("blocks")
        self.default = read("default")
        self.fiber = read("fiber")
        self.methods = {"Fiber check": self.fiber, "Default": self.default}

    def test_external_replay(self):
        result = cohort.report(self.blocks, self.methods, draws=23)
        self.assertEqual(result["blocks"], 129)
        self.assertEqual(result["summary"]["Default"]["distant"], 221)
        self.assertEqual(result["summary"]["Fiber check"]["distant"], 42)
        self.assertEqual(result["pairs"]["Default"]["common"]["n"], 156)
        self.assertIn("47.48%", cohort.render(result))

    def test_missing_results_and_strata(self):
        key = next(iter(self.default))
        old = self.default.pop(key)
        with self.assertRaisesRegex(ValueError, "exactly"):
            cohort.report(self.blocks, self.methods, draws=10)
        self.default[key] = old
        with self.assertRaisesRegex(ValueError, "positive"):
            cohort.report(self.blocks, self.methods, draws=0)
        invalid = {k.replace("PHerc1451-", "PHerc0841-"): v for k, v in self.blocks.items()}
        with self.assertRaisesRegex(ValueError, "15 scrolls"):
            cohort.report(invalid, {"Bad": dict.fromkeys(invalid, old)}, draws=5)

    def test_no_shared_starts_on_one_scroll(self):
        for key in self.default:
            if key.startswith("PHerc1451-"):
                self.default[key] = empty(self.default[key])
        report = cohort.report(self.blocks, self.methods, draws=8)
        pair = report["pairs"]["Default"]["common"]
        self.assertEqual(pair["scrolls"], 14)
        self.assertIsNone(pair["candidate"])
        self.assertIsNone(pair["Default"])
        self.assertIn("14/15 | — | — |", cohort.render(report))

    def test_complete_abstention(self):
        self.methods["Stopped"] = {k: empty(v) for k, v in self.default.items()}
        result = cohort.report(self.blocks, self.methods, draws=5)
        self.assertIn("Stopped | 0.00% | — | 0/216 | 0/15 | 0/0 | — | 0 |",
                      cohort.render(result))


if __name__ == "__main__":
    unittest.main()
