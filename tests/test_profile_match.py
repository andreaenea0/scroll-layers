"""Blinded input, fixture recovery and TIFXYZ invariants for profile matching."""

import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile

from recto.flow.mend import mend, publish
from scroll_layers.profile_match import propose
from scroll_layers.tifxyz import read_tifxyz


def fixture(pitch=20):
    y, x = np.indices((17, 20))
    grid = np.stack([100 + pitch * x, 100 + pitch * y, 150 + 0 * y], -1).astype("f4")
    mask = (y - 8) ** 2 + (x - 10) ** 2 < 16
    mask[8, 10] = False
    grid[mask] = -1
    return grid, mask


def samples(p):
    z = p[..., 2] - 150
    return 190 * np.exp(-0.5 * (z / 2.0) ** 2)


class ProfileTest(unittest.TestCase):
    def test_mask_is_not_an_initial_guess(self):
        for pitch, source in ((20, "m7"), (20, "ct20"), (2, "ct2")):
            q, m = fixture(pitch)
            dirty = q.copy()
            dirty[m] = np.nan
            p = propose(q, m, samples, source=source)
            np.testing.assert_array_equal(p, propose(dirty, m, samples, source=source))
            np.testing.assert_array_equal(p[~m], q[~m])
            np.testing.assert_allclose(p[m, 2], 150.0, atol=0.01)

    def test_no_signal_or_overlapping_user_mask(self):
        g, m = fixture()
        for read, exclude, reason in (
            (lambda p: np.zeros(p.shape[:-1]), None, "empty profiles"),
            (samples, m, "explicit mask"),
        ):
            p, valid, report = mend(g, ~m, read, exclude=exclude)
            np.testing.assert_array_equal(valid, ~m)
            np.testing.assert_array_equal(p, g)
            self.assertEqual(report[0]["status"], reason)

    def test_no_exterior_fill_or_bad_rim(self):
        g, m = fixture()
        g[:2] = -1
        m[:2] = True
        p, valid, report = mend(g, ~m, samples)
        self.assertEqual(len(report), 1)
        self.assertFalse(valid[:2].any())
        np.testing.assert_array_equal(p[:2], g[:2])
        with self.assertRaises(ValueError):
            propose(g, m, samples)

    def test_disk_round_trip(self):
        g, m = fixture()
        p, valid, report = mend(g, ~m, samples)
        self.assertTrue(valid.all())
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "candidate"
            publish(out, p, valid, ~m, report, "fixture")
            q, ok, doc = read_tifxyz(out / "candidate.tifxyz")
            self.assertEqual(doc["scale"], [0.05, 0.05])
            np.testing.assert_array_equal(q, p)
            np.testing.assert_array_equal(q[~m], g[~m])
            np.testing.assert_array_equal(tifffile.imread(out / "inferred.tif") > 0, m)
            points = json.loads((out / "check.vcobj").read_text())["collections"]["1"]["points"]
            self.assertEqual(len(points), 1)
            np.testing.assert_array_equal(points["1"]["p"], q[report[0]["row"], report[0]["col"]])
            with self.assertRaises(FileExistsError):
                publish(out, p, ok, ~m, report, "fixture")


if __name__ == "__main__":
    unittest.main()
