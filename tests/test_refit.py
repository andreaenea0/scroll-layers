"""Exercise CT-only fill correction on measured profiles and missing regions."""
from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import tifffile

from scroll_layers.balance import balance, validate_support
from scroll_layers.cli import main
from scroll_layers.refit import refit, _joint
from scroll_layers.refit_cli import NineScan
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz


def sample():
    y, x = np.indices((15, 15))
    dist = (y-7)**2+(x-7)**2
    mask = dist <= 16
    p = np.stack((22.+x*18., 22.+y*18., 60.+0.*x), axis=2).astype("f")
    fill = p.copy()
    fill[:, :, 2] += 5.*np.maximum(0., 1.-dist/16.)**2
    p[mask] = -1.
    z = np.arange(120)
    data = np.rint(45.+128.*np.exp(-.5*((z-60.)/2.5)**2)).astype("u1")
    return p, fill, mask, np.broadcast_to(data[:, None, None], (120, 296, 296))


def fit(scan, base, fill, support="strict"):
    return refit(scan, base, fill, pitch=18., voxel_um=9.604, support=support)


class RefitTest(unittest.TestCase):
    def setUp(self):
        self.p, self.q, self.gap, self.scan = sample()

    def test_move_toward_observed_sheet(self):
        before = self.q.copy()
        q, valid, rows = fit(self.scan, self.p, self.q)
        self.assertEqual(rows[0]["status"], "refined")
        self.assertTrue(valid.all())
        self.assertLess(abs(float(q[7, 7, 2])-60.), 2.)
        np.testing.assert_array_equal(q[~self.gap], self.p[~self.gap])
        np.testing.assert_array_equal(before, self.q)
        self.assertTrue((self.p[self.gap] == -1.).all())
        self.assertLessEqual(rows[0]["max_rotation_deg"], 30.)

    def test_reverse_rows(self):
        q, _, _ = fit(self.scan, self.p, self.q)
        r, _, _ = fit(self.scan, self.p[::-1], self.q[::-1])
        np.testing.assert_allclose(q, r[::-1], rtol=0., atol=.005)

    def test_joint_matches_separate(self):
        both = _joint(self.scan, self.p, self.q, 18., 9.604, (0, 2))
        for k, s in ((0, "strict"), (2, "compact")):
            q, valid, _ = fit(self.scan, self.p, self.q, s)
            np.testing.assert_array_equal(q, both[k][0])
            np.testing.assert_array_equal(valid, both[k][1])

    def test_no_contrast_or_no_ct(self):
        for value in (0, 88):
            image = np.broadcast_to(np.uint8(value), self.scan.shape)
            q, _, rows = fit(image, self.p, self.q)
            self.assertNotEqual(rows[0]["status"], "refined")
            np.testing.assert_array_equal(q, self.q)

    def test_no_motion_at_missing_position(self):
        image = self.scan.copy()
        x, y = self.q[7, 7, :2].astype(int)
        image[:, y-2:y+2, x-2:x+2] = 0
        q, _, _ = fit(image, self.p, self.q)
        np.testing.assert_array_equal(q[6:9, 6:9], self.q[6:9, 6:9])
        np.testing.assert_array_equal(q[~self.gap], self.p[~self.gap])

    def test_damaged_partial_and_unbounded(self):
        self.q[7, 7] = -1.
        self.p[:2, :2] = -1.
        q, ok, rows = fit(self.scan, self.p, self.q)
        self.assertEqual(rows[0]["status"], "partial fill omitted")
        self.assertFalse(ok[self.gap].any())
        np.testing.assert_array_equal(q, self.p)

    def test_restore_measured_coordinates(self):
        self.q[~self.gap, 2] += 1.
        q, _, _ = fit(self.scan, self.p, self.q)
        np.testing.assert_array_equal(q[~self.gap], self.p[~self.gap])

    def test_refuse_inputs(self):
        self.assertRaises(ValueError, fit, self.scan, self.p, self.q, "absent")
        self.assertRaises(ValueError, fit, self.scan, self.p, self.q[:-1])
        self.assertRaises(ValueError, fit, self.scan, self.p, self.q+8.)
        self.assertRaises(ValueError, refit, self.scan, self.p, self.q, voxel_um=2.4)
        self.assertRaises(ValueError, refit, self.scan, self.p, self.q, voxel_um=9., pitch=25.)
        self.assertRaises(ValueError, fit, np.zeros(self.scan.shape, dtype="u2"), self.p, self.q)
        self.assertRaises(ValueError, NineScan, "unused", workers=0)

    def test_weight_changes_only_supported_geometry(self):
        prior = fit(self.scan, self.p, self.q)
        for flag, factor in ((0, .5), (1, .5), (2, .8), (3, .8)):
            layer = np.full(self.gap.shape, flag, "u1")
            q, ok, notes = balance(self.scan, self.p, self.q, prior, layer, pitch=18.)
            self.assertTrue(ok.all())
            self.assertEqual(notes[0]["status"], "refined")
            np.testing.assert_allclose(q-self.q, factor*(prior[0]-self.q), rtol=0., atol=1e-4)
            self.assertIn("undamped", notes[0])
            self.assertNotIn("undamped", prior[2][0])
        self.assertRaises(ValueError, validate_support, layer.astype("f"), self.gap.shape)
        self.assertRaises(ValueError, validate_support, layer[1:], self.gap.shape)
        self.assertRaises(ValueError, validate_support, layer+1, self.gap.shape)

    def test_weighted_rechecks_support(self):
        prior = fit(self.scan, self.p, self.q)
        layer = np.ones(self.gap.shape, "u1")
        blank = np.zeros_like(self.scan)
        q, ok, notes = balance(blank, self.p, self.q, prior, layer, pitch=18.)
        self.assertEqual(notes[0]["status"], "insufficient CT after damping")
        np.testing.assert_array_equal(q, self.q)

    def test_weighted_cli(self):
        with TemporaryDirectory() as temp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            root = Path(temp)
            out = root/"result"
            for name, grid in (("original", self.p), ("fill", self.q)):
                write_tifxyz(root/name, grid, grid[..., 0] >= 0., pitch=(18., 18.), voxel_um=9.604)
            np.save(root/"scan.npy", self.scan, allow_pickle=False)
            path = root/"support.tif"
            layer = np.ones(self.gap.shape, "u1")
            args = ["refit", "--original", str(root/"original"), "--fill", str(root/"fill"),
                    "--volume", str(root/"scan.npy"), "--out", str(out), "--voxel-um", "9.604",
                    "--inpaint-support", str(path)]
            tifffile.imwrite(path, layer[1:])
            self.assertRaises(SystemExit, main, args)
            self.assertFalse(out.exists())
            tifffile.imwrite(path, layer)
            self.assertEqual(main(args), 0)
            q, valid, info = read_tifxyz(out/"surface.tifxyz")
            self.assertEqual(info["proposal"]["operation"], "support-weighted CT refit")
            self.assertTrue(valid.all())
            np.testing.assert_array_equal(q[~self.gap], self.p[~self.gap])
            self.assertTrue(61. < q[7, 7, 2] < 64.)
            self.assertRaises(SystemExit, main, args)

    def test_live_cli(self):
        with TemporaryDirectory() as temp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            root = Path(temp)
            out = root/"result"
            for name, grid in (("original", self.p), ("fill", self.q)):
                write_tifxyz(root/name, grid, grid[..., 0] >= 0., pitch=(18., 18.), voxel_um=9.604)
            np.save(root/"scan.npy", self.scan, allow_pickle=False)
            args = ["refit", "--original", str(root/"original"), "--fill", str(root/"fill"),
                    "--volume", str(root/"scan.npy"), "--out", str(out)]
            self.assertRaises(SystemExit, main, args)
            self.assertRaises(SystemExit, main, args+["--voxel-um", "9.62"])
            args += ["--voxel-um", "9.604"]
            self.assertEqual(main(args), 0)
            q, valid, meta = read_tifxyz(out/"surface.tifxyz")
            self.assertTrue(valid.all())
            np.testing.assert_array_equal(q[~self.gap], self.p[~self.gap])
            report = json.loads((out/"report.json").read_bytes())
            self.assertEqual(report, meta["proposal"])
            marker = report["review"][0]
            xy = json.loads((out/"inspect.json").read_bytes())["collections"]["1"]["points"]["1"]["p"]
            self.assertEqual(xy, q[marker["row"], marker["col"]].tolist())
            self.assertRaises(SystemExit, main, args)
            args[8] = str(root/"original"/"out")
            self.assertRaises(SystemExit, main, args)
            args[8] = str(root/"blank")
            np.save(root/"scan.npy", np.zeros(self.scan.shape, "u1"), allow_pickle=False)
            self.assertEqual(main(args), 3)
            self.assertEqual([p.name for p in (root/"blank").iterdir()], ["report.json"])


if __name__ == "__main__":
    unittest.main()
