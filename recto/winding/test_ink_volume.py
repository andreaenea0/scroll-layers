"""Native axes and exact value round trip for Ink Volume."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import zarr

from recto.winding.ink_volume import export, highlight


class TestVolume(unittest.TestCase):
    def test_roundtrip(self):
        raw = np.zeros((256, 256, 256), dtype="u1")
        s = np.zeros(raw.shape, "f4")
        raw[110, 135, 81] = 221
        s[105:116, 130:141, 76:87] = 0.81
        s[:5] = 1.0
        start = np.array([1600, 2000, 3100])
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d) / "out"
            self.assertEqual(export(folder, raw, s, start, 8.64), 1)
            g = zarr.open_group(str(folder / "cube.ome.zarr"), mode="r")
            self.assertEqual(g["0"].shape, (2, 256, 256, 256))
            self.assertEqual(g["0"].dtype, np.float32)
            np.testing.assert_array_equal(g["0"][0], raw)
            np.testing.assert_array_equal(g["0"][1], s)
            m = g.attrs["multiscales"][0]
            self.assertEqual([x["name"] for x in m["axes"]], list("czyx"))
            a, b = m["datasets"][0]["coordinateTransformations"]
            np.testing.assert_allclose(a["scale"], [1, 8.64, 8.64, 8.64])
            np.testing.assert_allclose(b["translation"], [0, *(start * 8.64)])
            markers = json.loads((folder / "review.json").read_bytes())["collections"]["1"][
                "points"
            ]
            self.assertEqual(markers["1"]["p"], [3181, 2135, 1710])
            with (folder / "peaks.csv").open(newline="") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(
                [int(rows[0][key]) for key in ["local_z", "local_y", "local_x"]], [110, 135, 81]
            )
            with self.assertRaises(FileExistsError):
                export(folder, raw, s, start, 8.64)

    def test_no_markers(self):
        self.assertEqual(highlight(np.zeros((48, 48, 48), "f4")), [])


if __name__ == "__main__":
    unittest.main()
