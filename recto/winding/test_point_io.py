# SPDX-License-Identifier: MIT
"""Use only synthetic pixel stacks and one-point exports."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import tifffile

from . import folio, ink_trace, point_patch
from .point_io import point_in_scan


class PointImport(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.scan = self.root / "synthetic.zarr"
        self.scan.mkdir()
        (self.scan / "metadata.json").write_text(json.dumps({"id": "test-volume"}))
        self.file = self.root / "point.json"
        self.point = {"p": [39.1, 38, 37]}
        self.group = dict(points={"53": self.point}, scale_factor=0.5)
        self.doc = dict(vc_pointcollections_json_version="1",
                        coordinates=dict(volume_uuid="test-volume", scale_factor=None),
                        collections={"14": self.group})

    def read(self, **kw):
        self.file.write_text(json.dumps(self.doc))
        return point_in_scan(self.file, self.scan, **kw)

    def test_native(self):
        xyz, uid, report = self.read()
        self.assertEqual(xyz, [78, 76, 74])
        self.assertAlmostEqual(report["rounding_distance"], 0.2)
        self.assertFalse(report["assumed_native_scale"])
        self.assertEqual(uid, "test-volume")
        del self.group["scale_factor"]
        self.assertTrue(self.read()[2]["assumed_native_scale"])
        self.assertEqual(self.read(scale=0.5)[0], xyz)

    def test_disagree(self):
        for kw in (dict(volume="other"), dict(scale=2)):
            with self.assertRaises(ValueError):
                self.read(**kw)
        self.group["coordinates"] = {"scale_factor": 0.5, "volume_uuid": "other"}
        with self.assertRaises(ValueError):
            self.read()
        self.group["coordinates"] = {"unrecognized": "test"}
        with self.assertRaises(ValueError):
            self.read()

    def test_invalid(self):
        for bad in (False, 0, -0.5, float("inf"), "0.5"):
            self.group["scale_factor"] = bad
            with self.assertRaises(ValueError):
                self.read()
        self.group["scale_factor"] = 0.5
        for bad in (None, [1, 2], [1, 2, True], [1, float("nan"), 3]):
            self.point["p"] = bad
            with self.assertRaises(ValueError):
                self.read()
        self.point["p"] = [39.1, 38, 37]
        self.group["points"]["54"] = self.point
        with self.assertRaises(ValueError):
            self.read()

    def test_level_zero_outputs(self):
        xyz, uid, report = self.read()
        z, y, x = np.ogrid[:150, :154, :159]
        raw = (120 + 80 * np.cos((y - 76 + 0.02 * z + 0.03 * x) / 3)).astype("u1")
        grid, _ = point_patch.extract(raw, xyz)
        np.testing.assert_array_equal(grid[16, 16], xyz)
        folder = self.root / "surface"
        folio.export(folder, grid, uid, report)
        self.check_output(folder, grid, 0.25)
        origin = np.array([3, 5, 7])
        folder = self.root / "trace"
        ink_trace.export(folder, grid[::-1, :, ::-1] - origin, origin, uid)
        self.check_output(folder, grid[::-1], 0.5)

    def check_output(self, folder, xyz, pitch):
        meta = json.loads((folder / "meta.json").read_text())
        self.assertEqual(meta["coordinates"], dict(volume_uuid="test-volume", scale_factor=1))
        self.assertEqual(meta["scale"], [pitch, pitch])
        for i, t in enumerate("xyz"):
            np.testing.assert_array_equal(tifffile.imread(folder / f"{t}.tif"), xyz[..., i])


if __name__ == "__main__":
    unittest.main()
