"""The offline geometry audit must detect unrecorded source changes."""
import unittest
from unittest.mock import patch

from bench import paired_verify as check


class PairedEvidence(unittest.TestCase):
    def test_published_digests(self):
        rows, report = check.published()
        self.assertEqual(len(rows), 141)
        self.assertEqual(sum(map(len, rows.values())), 705)
        self.assertEqual(report["sources"]["scroll_layers/tifxyz.py"], check.OLD_READER)
        self.assertEqual(check.version()["scroll_layers/tifxyz.py"], check.READER)

    def test_unknown_reader_or_method_requires_new_evidence(self):
        known = check.version()
        for name in ("scroll_layers/tifxyz.py", "bench/paired_trial.py", "scroll_layers/refit.py"):
            with self.subTest(name=name), patch.object(check, "version", return_value={**known, name: "0"*64}):
                with self.assertRaises(ValueError):
                    check.published()


if __name__ == "__main__":
    unittest.main()
