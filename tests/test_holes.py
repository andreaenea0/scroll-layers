"""Bounded missing geometry and preservation of existing TIFXYZ vertices."""

import contextlib
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from scroll_layers._patch import components, fit_patch
from scroll_layers.cli import main
from scroll_layers.holes import repair_holes
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz


def sample():
    r, c = np.indices((11, 12))
    truth = np.stack((16+20*c, 18+20*r, 31+0*r), axis=-1).astype("f4")
    mask = np.zeros_like(c, bool)
    mask[4:7, 5:8] = True
    mask[6, 7] = False
    data = truth.copy()
    data[mask] = -1.
    volume = np.full((64, 248, 256), 70, np.uint8)
    volume[29:34] = 123
    return volume, data, ~mask, truth


class TestHoles(unittest.TestCase):
    def test_patch_does_not_read_original_masked_values(self):
        image, xyz, good, target = sample()
        initial, obs, info = fit_patch(image, xyz, ~good)
        xyz[~good] = np.nan
        other, flag, extra = fit_patch(image, xyz, ~good)
        self.assertEqual(info, extra)
        np.testing.assert_array_equal(flag, obs)
        for k, proposal in initial.items():
            np.testing.assert_array_equal(proposal, other[k])
            np.testing.assert_array_equal(proposal[good], target[good])
            np.testing.assert_allclose(proposal[~good], target[~good], atol=.02)

    def test_immutable_and_idempotent(self):
        image, xyz, good, target = sample()
        proposed, valid, rows = repair_holes(image, xyz, good)
        self.assertTrue(valid.all(), rows)
        self.assertEqual(rows[0]["status"], "proposed")
        self.assertEqual(rows[0]["vertices"], 8)
        np.testing.assert_array_equal(proposed[good], target[good])
        self.assertTrue((xyz[~good] == -1.).all())
        again, mask, doc = repair_holes(image, proposed, valid)
        np.testing.assert_array_equal(again, proposed)
        np.testing.assert_array_equal(mask, valid)
        self.assertFalse(doc)

    def test_diagonal_corridor_connects_to_exterior(self):
        image, xyz, good, _ = sample()
        good[np.arange(5), 1+np.arange(5)] = False
        self.assertEqual(list(components(good)), [])
        out, valid, rows = repair_holes(image, xyz, good)
        np.testing.assert_array_equal(out, xyz)
        np.testing.assert_array_equal(valid, good)
        self.assertFalse(rows)

    def test_remote_interior_faces(self):
        image, xyz, good, truth = sample()
        other = truth.copy()
        other[..., 2] += 3.
        grid = np.concatenate((xyz, np.full_like(xyz[:2], -1.), other))
        ok = grid[..., 0] >= 0.
        out, valid, rows = repair_holes(image, grid, ok)
        np.testing.assert_array_equal(out, grid)
        np.testing.assert_array_equal(valid, ok)
        self.assertEqual(rows[0]["status"], "remote collision risk")

    def test_missing_support_rejects_whole_component(self):
        image, xyz, good, _ = sample()
        for kind in ("constant", "missing slab", "no data"):
            block = image.copy()
            if kind == "missing slab":
                block[:, 128] = 0  # half way between two known rows
            else:
                block.fill(0 if kind == "no data" else 115)
            out, mask, rows = repair_holes(block, xyz, good)
            self.assertEqual(rows[0]["status"], "unsupported CT", kind)
            np.testing.assert_array_equal(out, xyz)
            np.testing.assert_array_equal(mask, good)

    def test_screens_and_size_bound(self):
        image, xyz, good, _ = sample()
        _, mask, rows = repair_holes(image, xyz, good, max_vertices=7)
        np.testing.assert_array_equal(mask, good)
        self.assertEqual(rows[0]["status"], "too large")
        for kwargs in (dict(level="anything"), dict(max_vertices=501), dict(clearance=-1)):
            with self.assertRaises(ValueError):
                repair_holes(image, xyz, good, **kwargs)
        with self.assertRaises(ValueError):
            repair_holes(image, xyz.astype("f8"), good)
        with self.assertRaises(ValueError):
            fit_patch(image, xyz, good)

    def test_incomplete_collar_is_withheld(self):
        image, xyz, good, _ = sample()
        good[3, 3] = False
        out, valid, rows = repair_holes(image, xyz, good)
        self.assertEqual(len(rows), 2)
        self.assertEqual([r["status"] for r in rows], ["incomplete context"]*2)
        np.testing.assert_array_equal(valid, good)
        np.testing.assert_array_equal(out, xyz)

    def test_cli_writes_new_surface_and_marker(self):
        image, xyz, good, _ = sample()
        with TemporaryDirectory() as d:
            root = Path(d)
            src, dst = root/"old", root/"new"
            volume, points = root/"ct.npy", root/"inspect.json"
            np.save(volume, image)
            write_tifxyz(src, xyz, good, pitch=(20., 20.), voxel_um=8.64)
            args = ["holes", "--volume", str(volume), "--surface", str(src), "--out", str(dst),
                    "--review-points", str(points)]
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                self.assertEqual(main(args), 0)
            report = json.loads(output.getvalue())
            self.assertEqual(report["proposed_vertices"], 8)
            old, before, original = read_tifxyz(src)
            new, after, proposal = read_tifxyz(dst)
            self.assertNotEqual(proposal["uuid"], original["uuid"])
            self.assertEqual(proposal["voxel_size_um"], 8.64)
            self.assertTrue(after.all())
            np.testing.assert_array_equal(before, good)
            np.testing.assert_array_equal(old, xyz)
            np.testing.assert_array_equal(new[good], old[good])
            queue = json.loads(points.read_text())["collections"]["1"]["points"]
            self.assertEqual(len(queue), 1)
            self.assertEqual(queue["1"]["p"], report["review"][0]["xyz"])
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main(args)
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main(args[:5]+["--out", str(src/"inside")])
            self.assertFalse((src/"inside").exists())

    def test_outside_original_is_explicitly_preserved(self):
        image, xyz, good, _ = sample()
        xyz[0, 0, 2] += 100.
        with TemporaryDirectory() as d:
            root = Path(d)
            volume, out = root/"measured.npy", root/"new"
            np.save(volume, image)
            write_tifxyz(root/"source", xyz, good, pitch=(20., 20.))
            args = ["holes", "--surface", str(root/"source"), "--out", str(out),
                    "--volume", str(volume)]
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main(args)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(args+["--preserve-outside"]), 0)
            proposal, after, doc = read_tifxyz(out)
            np.testing.assert_array_equal(proposal[good], xyz[good])
            self.assertTrue(after.all())
            self.assertEqual(doc["proposal"]["outside_kept"], 1)

    def test_cli_abstention(self):
        image, xyz, good, _ = sample()
        with TemporaryDirectory() as d:
            root = Path(d)
            volume, out, points = root/"flat.npy", root/"new", root/"review.json"
            np.save(volume, image*0)
            write_tifxyz(root/"source", xyz, good, pitch=(20., 20.))
            with contextlib.redirect_stdout(io.StringIO()):
                code = main(["holes", "--surface", str(root/"source"), "--out", str(out),
                             "--volume", str(volume), "--review-points", str(points)])
            self.assertEqual(code, 3)
            self.assertFalse(out.exists() or points.exists())


if __name__ == "__main__":
    unittest.main()
