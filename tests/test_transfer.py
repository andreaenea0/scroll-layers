"""Exercise masked normal transfer including geometry, abstention and disk I/O."""
import io
import json
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from scroll_layers.cli import main
from scroll_layers.gap_donor import propose
from scroll_layers.overlap import Donor, refine
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz


def example(shift=5., pitch=20.):
    y, x = np.indices((25, 29))
    r = (y-12)**2+(x-14)**2
    circle = r <= 36
    plain = np.stack((40.+x*pitch, 50.+y*pitch, 100.+0.*x), -1).astype("f")
    raised = plain.copy()
    raised[..., 2] += shift*np.maximum(0., 1.-r/36.)**2
    punched = plain.copy()
    punched[circle] = -1.
    return punched, plain, raised, circle


class TestTransfer(unittest.TestCase):
    def setUp(self):
        self.base, self.fill, self.source, self.mask = example()

    def test_exact_pins_and_lower_normal_error(self):
        source = self.source.copy()
        changed, valid, rows = refine(self.base, self.fill, [Donor(source)])
        self.assertEqual(rows[0]["status"], "refined")
        self.assertTrue(valid.all())
        np.testing.assert_array_equal(changed[~self.mask], self.base[~self.mask])
        self.assertLess(float(np.max(abs(changed-self.source))), .02)
        np.testing.assert_array_equal(source, self.source)
        self.assertTrue(np.all(self.base[self.mask] == -1.))
        self.assertLessEqual(rows[0]["max_rotation_deg"], 30.)

    def test_shifted_chart_and_reverse_orientation(self):
        ref = self.source[::-1].copy()
        ref[..., 0] += 7.
        changed, valid, rows = refine(self.base, self.fill, [Donor(ref)])
        self.assertTrue(valid.all())
        self.assertEqual(rows[0]["status"], "refined")
        self.assertGreater(changed[12, 14, 2], 104.5)

    def test_inconsistent_donors(self):
        rival = example(-5.)[2]
        changed, _, rows = refine(self.base, self.fill, [Donor(self.source), Donor(rival)])
        self.assertEqual(rows[0]["status"], "conflicting donors")
        np.testing.assert_array_equal(changed, self.fill)

    def test_distant_donor_abstention(self):
        wrong = self.source.copy()
        wrong[..., 2] += 9.
        changed, _, rows = refine(self.base, self.fill, [Donor(wrong)])
        self.assertEqual(rows[0]["status"], "rim disagreement")
        np.testing.assert_array_equal(changed, self.fill)

    def test_partial_gap_and_exterior_omitted(self):
        self.base[:2, :2] = -1.
        self.fill[12, 14] = -1.
        grid, valid, rows = refine(self.base, self.fill, [Donor(self.source)])
        self.assertEqual(rows[0]["status"], "partial fill omitted")
        np.testing.assert_array_equal(grid, self.base)
        self.assertFalse(valid[self.mask].any())
        self.assertFalse(valid[:2, :2].any())

    def test_altered_fill_does_not_change_known_vertices(self):
        self.fill[0, 0, 2] += 2.
        changed, _, rows = refine(self.base, self.fill, [Donor(self.source)])
        self.assertEqual(rows[0]["status"], "refined")
        np.testing.assert_array_equal(changed[~self.mask], self.base[~self.mask])

    def test_partial_donor(self):
        self.source[10:16, 10:17] = -1.
        actual, _, rows = refine(self.base, self.fill, [Donor(self.source)])
        self.assertEqual(rows[0]["status"], "partial overlap")
        np.testing.assert_array_equal(actual, self.fill)

    def test_unrelated_patch(self):
        moved = self.source.copy()
        moved[..., 0] += 1000.
        _, _, rows = refine(self.base, self.fill, [Donor(moved)])
        self.assertEqual(rows[0]["status"], "no nearby trace")

    def test_reject_bad_inputs(self):
        self.assertRaises(ValueError, refine, self.base, self.fill, [])
        self.assertRaises(ValueError, refine, self.base, self.fill[1:], [Donor(self.source)])
        self.assertRaises(ValueError, refine, self.base, self.fill, [Donor(self.source)], pitch=8.)
        self.assertRaises(ValueError, Donor, np.full_like(self.fill, -1.))
        self.base[2, 2] = np.nan
        self.assertRaises(ValueError, refine, self.base, self.fill, [Donor(self.source)])

    def test_direct_single_hole(self):
        actual, valid, rows = propose(self.base, [Donor(self.source)])
        self.assertTrue(valid.all())
        self.assertEqual(rows[0]["peak_rc"], [12, 14])
        self.assertGreater(actual[12, 14, 2], 104.5)
        np.testing.assert_array_equal(actual[~self.mask], self.base[~self.mask])
        self.assertTrue((self.base[self.mask] == -1.).all())

    def test_direct_no_fallback(self):
        self.base[:2, :2] = -1.
        self.source[..., 2] += 20.
        actual, valid, rows = propose(self.base, [Donor(self.source)])
        np.testing.assert_array_equal(actual, self.base)
        self.assertFalse(valid[self.mask].any())
        self.assertFalse(valid[:2, :2].any())
        self.assertEqual(len(rows), 1)
        self.assertNotEqual(rows[0]["status"], "refined")

    def test_direct_complete_overlap_required(self):
        self.source[12, 14] = -1.
        actual, valid, rows = propose(self.base, [Donor(self.source)])
        self.assertEqual(rows[0]["status"], "insufficient donor support")
        np.testing.assert_array_equal(actual, self.base)
        self.assertFalse(valid[self.mask].any())

    def test_direct_only_one_of_two(self):
        self.base[3, 3] = -1.
        self.source[3, 3] = -1.
        actual, valid, rows = propose(self.base, [Donor(self.source)])
        self.assertEqual(len(rows), 2)
        self.assertNotEqual(rows[0]["status"], "refined")
        self.assertEqual(rows[1]["status"], "refined")
        self.assertFalse(valid[3, 3])
        self.assertTrue(valid[self.mask].all())
        np.testing.assert_array_equal(actual[~self.mask], self.base[~self.mask])

    def test_direct_short_and_broken_collar(self):
        for coord in [(1, 5), (4, 14)]:
            p = self.base.copy()
            p[coord] = -1.
            actual, valid, rows = propose(p, [Donor(self.source)])
            self.assertNotEqual(rows[0]["status"], "refined")
            self.assertFalse(valid[coord])
            if coord == (4, 14):
                self.assertEqual(rows[-1]["status"], "incomplete collar")
                np.testing.assert_array_equal(actual, p)

    def test_direct_reject_bad_inputs(self):
        self.assertRaises(ValueError, propose, self.base, [])
        self.assertRaises(ValueError, propose, self.base, [self.source])
        self.assertRaises(ValueError, propose, self.base, [Donor(self.source)], pitch=np.inf)
        self.assertRaises(ValueError, propose, self.base*0-1, [Donor(self.source)])

    def test_cli_direct_and_abstention(self):
        with TemporaryDirectory() as temp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            root = Path(temp)
            out = root/"accepted"
            write_tifxyz(root/"original", self.base, ~self.mask, pitch=(20., 20.))
            write_tifxyz(root/"donor", self.source, self.source[..., 0] >= 0., pitch=(20., 20.))
            argv = ["transfer", "--original", str(root/"original"), "--donor", str(root/"donor"),
                    "--out", str(out)]
            self.assertEqual(main(argv), 0)
            actual, valid, meta = read_tifxyz(out/"surface.tifxyz")
            self.assertTrue(valid.all())
            np.testing.assert_array_equal(actual[~self.mask], self.base[~self.mask])
            report = json.loads((out/"report.json").read_bytes())
            self.assertEqual(meta["proposal"], report)
            self.assertEqual(report["operation"], "direct donor")
            self.assertIsNone(report["fill_sha256"])
            self.assertEqual(report["changed"], self.mask.sum())
            self.assertEqual(report["review"][0]["xyz"], actual[12, 14].tolist())

            self.source[..., 2] += 9.
            write_tifxyz(root/"wrong", self.source, self.source[..., 0] >= 0., pitch=(20., 20.))
            argv[4] = str(root/"wrong")
            argv[6] = str(root/"abstain")
            self.assertEqual(main(argv), 3)
            self.assertEqual([p.name for p in (root/"abstain").iterdir()], ["report.json"])

    def test_cli_round_trip(self):
        with TemporaryDirectory() as temp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            root = Path(temp)
            out = root/"result"
            for name, grid in (("original", self.base), ("filled", self.fill), ("donor", self.source)):
                write_tifxyz(root/name, grid, grid[..., 0] >= 0., pitch=(20., 20.))
            argv = ["transfer", "--original", str(root/"original"), "--fill", str(root/"filled"),
                    "--donor", str(root/"donor"), "--out", str(out), "--voxel-um", "9.604"]
            self.assertEqual(main(argv), 0)
            actual, present, meta = read_tifxyz(out/"surface.tifxyz")
            self.assertTrue(present.all())
            np.testing.assert_array_equal(actual[~self.mask], self.base[~self.mask])
            report = json.loads((out/"report.json").read_bytes())
            self.assertEqual(report, meta["proposal"])
            self.assertEqual(report["updated_gaps"], 1)
            pts = json.loads((out/"inspect.json").read_bytes())["collections"]["1"]["points"]
            self.assertEqual(pts["1"]["p"], actual[12, 14].tolist())
            self.assertRaises(SystemExit, main, argv)
            argv[8] = str(root/"original"/"output")
            self.assertRaises(SystemExit, main, argv)


if __name__ == "__main__":
    unittest.main()
