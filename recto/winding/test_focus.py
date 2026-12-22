# SPDX-License-Identifier: MIT
"""Plan from a pasted URL and a Focus, then trace a collection in a sparse native CT."""
from pathlib import Path
import json
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import tifffile

from . import ink_focus as f


U = "s3://vesuvius-challenge-open-data/PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr"


class TestFocus(unittest.TestCase):
    def test_from_vc3d(self):
        src, uid, pitch, lev = f.source(U)
        self.assertEqual((uid, pitch, lev), ("20250821151531", 9.366, None))
        self.assertEqual(f.source(src + "/0/"), f.source(U))
        xyz, level = f.focus("3584, 4160, 14336", None, None)
        self.assertEqual(level, 0)
        low = f.crop([19400, 7703, 7703], xyz)
        np.testing.assert_array_equal(low, [14208, 4032, 3456])
        self.assertEqual(len(f.keys(low, np.full(3, 256))), 12)
        _, _, _, level = f.source(src + "#vc-base-scale=2")
        np.testing.assert_array_equal(f.focus("896,1040,3584", None, level)[0], xyz)
        with self.assertRaises(ValueError):
            f.focus("896,1040,3584", 1, level)
        with self.assertRaises(ValueError):
            f.source(src.replace("/volumes/", "/representations/"))
        with self.assertRaises(ValueError):
            f.source(src + "/3")
        with self.assertRaises(ValueError):
            f.focus("1,2,nan", 0, None)

    def test_aligned(self):
        low = f.crop([18000, 8400, 8400], [4171, 4171, 12148], True)
        np.testing.assert_array_equal(low, [12032, 4096, 4096])
        self.assertEqual(len(f.keys(low, np.full(3, 256))), 8)
        with self.assertRaises(ValueError):
            f.crop([600, 700, 800], [12, 14, 599], True)

    def test_reader(self):
        from types import SimpleNamespace
        def plan(**kw):
            opts = dict(xyz="256,256,256", collection=None, on_sheet=False, aligned=False,
                        slope=False, point_scale=None, level=None, fp32=False, reader_v3=False,
                        face=False)
            scan = SimpleNamespace(shape=(512,)*3, compressed=False, _path=lambda i: Path("."))
            return f.plan(scan, SimpleNamespace(**(opts | kw)), "20250821151531", None)[0]
        self.assertEqual(plan()["detector"], "argus-v3")
        self.assertEqual(plan()["direction"], "both")
        self.assertEqual(plan(reader_v3=True)["detector"], "reader-v3")
        self.assertEqual(plan(reader_v3=True, face=True)["direction"], "face")
        with self.assertRaises(ValueError):
            plan(on_sheet=True, face=True)
        with self.assertRaises(ValueError):
            plan(on_sheet=True, reader_v3=True)

    def test_marked(self):
        with TemporaryDirectory() as td:
            out = Path(td)/"trace"
            cache = Path(td)/"cache"
            src, uid, _, _ = f.source(U)
            c = cache/"volumes/PHerc0841"/U.split("/")[-1]/"0"
            c.mkdir(parents=True)
            f.save(c/".zarray", dict(zarr_format=2, shape=[512]*3, chunks=[128]*3, dtype="|u1",
                                    fill_value=0, order="C", filters=None, compressor=None,
                                    dimension_separator="/"))
            marks = Path(td)/"one.json"
            xyz = np.array([[196, 249, 196], [316, 249, 316], [316, 249, 196]])
            points = {str(i): dict(p=p.tolist()) for i, p in enumerate(xyz / 2)}
            f.save(marks, dict(vc_pointcollections_json_version="1",
                               coordinates=dict(volume_uuid=uid, scale_factor=0.5),
                               collections=dict(sheet=dict(points=points))))
            cmd = [src, str(out), "--cache", str(cache), "--collection", str(marks), "--slope"]
            f.main(cmd + ["--plan"])
            self.assertFalse(out.exists())
            with self.assertRaises(ValueError):
                f.main(cmd + ["--max-mib", "1"])
            self.assertFalse(out.exists())
            # Three fractional positions in VC3D units. The layer is planar in the native frame.
            for k in f.keys(np.array([128,121,128]), np.full(3, 256)):
                y = np.arange(128) + 128*k[1]
                band = np.where((y-249+4)%19 < 10, 170, 16).astype("u1")
                data = np.broadcast_to(band[None,:,None], (128,)*3)
                (c/".".join(map(str, k))).write_bytes(data.tobytes())
            f.main(cmd)
            result = json.loads((out/"focus.json").read_bytes())
            self.assertEqual(result["volume"], uid)
            self.assertEqual(result["missing"], 0)
            self.assertEqual(result["blocks"], 12)
            self.assertLess(result["max_mark_error"], 0.001)
            y = tifffile.imread(out/result["sheet"]/"y.tif")
            self.assertLess(float(np.max(abs(y[y>0]-249))), 0.01)
            self.assertFalse((out/"ink.zarr").exists())
            other = Path(td)/"patch"
            f.main([src, str(other), "--cache", str(cache), "--xyz", "256, 249, 256",
                    "--on-sheet", "--max-mib", "0"])
            note = json.loads((other/"focus.json").read_bytes())
            self.assertEqual(note["mode"], "mark")
            self.assertEqual(note["seed_error"], 0)
            self.assertLess(note["maximum_edge"], 6)
            self.assertEqual(note["blocks"], 8)
            self.assertEqual(note["size_zyx"], [145]*3)
            meta = json.loads((other/note["sheet"]/"meta.json").read_bytes())
            self.assertEqual(meta["volume"], uid)
            self.assertEqual(meta["scale"], [0.25, 0.25])
            with self.assertRaises(ValueError):
                f.main([src, str(other), "--cache", str(cache), "--xyz", "128, 128, 128",
                        "--on-sheet", "--aligned", "--plan"])


if __name__ == "__main__":
    unittest.main()
