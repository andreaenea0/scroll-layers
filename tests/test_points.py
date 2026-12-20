"""CLI and converter contract for the VC3D v1 interchange format."""

from contextlib import redirect_stdout, redirect_stderr
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from scroll_layers.cli import main
from scroll_layers.points import convert, read_collections, to_collections
from scroll_layers.span import Guides


def row(y, clicks):
    return {"name": "trace", "points": {
        str(2*i+1): {"p": [x, y, 80.], "creation_time": 10*i} for i, x in enumerate(clicks)
    }}


class Points(unittest.TestCase):
    def setUp(self):
        self.items = {8: row(35, [12, 72, 132, 192]), 2: row(275, [12, 72, 132, 192])}

    def test_numeric_id_and_creation_order(self):
        obj = self.items[8]["points"]
        self.items[8]["points"] = {"20": obj["3"], "13": obj["1"],
                                    "9": obj["7"], "103": obj["5"]}
        obj["1"]["creation_time"] = obj["3"]["creation_time"]
        g = convert(self.items, [8, 2], [4, 16])
        np.testing.assert_array_equal(g.xyz[:, :, 0], [[12, 72, 132, 192]]*2)
        np.testing.assert_array_equal(g.cols, [0, 3, 6, 9])

    def test_explicit_reversal(self):
        self.items[2] = row(275, [192, 132, 72, 12])
        with self.assertRaisesRegex(ValueError, "reverse"):
            convert(self.items, [8, 2], [0, 12])
        g = convert(self.items, [8, 2], [0, 12], reverse=[2])
        self.assertEqual(g.shape, (13, 10))
        np.testing.assert_array_equal(g.xyz[0, :, 0], g.xyz[1, :, 0])

    def test_arc_is_explicit_and_preserves_endpoints(self):
        self.items[2] = row(275, [12, 29, 86, 165, 192])
        with self.assertRaisesRegex(ValueError, "matching clicks"):
            convert(self.items, [8, 2], [0, 12])
        g = convert(self.items, [8, 2], [0, 12], resample=9)
        np.testing.assert_allclose(g.xyz[1, :, 0], [12, 72, 132, 192])
        with self.assertRaises(ValueError):
            convert(self.items, [8, 2], [0, 12], resample=15)
        with self.assertRaises(ValueError):
            convert(self.items, [8, 2], [0, 12], resample=9, cols=[0, 3, 6, 9])

    def test_input_guards(self):
        for ids, rev in (([8, 8], []), ([8, 13], []), ([2, 8], [5]), ([2, 8], [8, 8])):
            with self.assertRaises(ValueError):
                convert(self.items, ids, [0, 12], reverse=rev)
        record = self.items[2]["points"]["1"]
        for field, value in (("p", [True, 3, 4]), ("creation_time", 1.1),
                             ("p", [-1, -1, -1]), ("p", [1., 2., np.nan])):
            old, record[field] = record[field], value
            with self.assertRaises(ValueError):
                convert(self.items, [8, 2], [0, 12])
            record[field] = old

    def test_errors_in_json(self):
        with TemporaryDirectory() as d:
            f = Path(d)/"collection.json"
            for bad in ('{"collections": {}, "collections": {}}', '{}',
                        '{"vc_pointcollections_json_version":"1","collections":[]}',
                        '{"vc_pointcollections_json_version":"1","collections":{"01":{}}}'):
                f.write_text(bad)
                with self.assertRaises(ValueError):
                    read_collections(f)

    def test_cli_round_trip_no_overwrite(self):
        with TemporaryDirectory() as d:
            d = Path(d)
            first, anchors, exported = (d/name for name in ("in.json", "rows.json", "out.json"))
            first.write_text(json.dumps({"vc_pointcollections_json_version": "1",
                                         "collections": self.items}))
            start = ["points", "--file", str(first)]
            args = start+["--ids", "8", "2", "--rows", "4", "16", "--out", str(anchors)]
            buffer = io.StringIO()
            with redirect_stdout(buffer):
                self.assertEqual(main(start+["--list"]), 0)
            self.assertEqual([x["id"] for x in json.loads(buffer.getvalue())], [2, 8])
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                self.assertEqual(main(args), 0)
                data = anchors.read_bytes()
                with self.assertRaises(SystemExit):
                    main(args)
                self.assertEqual(data, anchors.read_bytes())
                main(["export-points", "--anchors", str(anchors), "--out", str(exported)])
            a = Guides.read(anchors)
            b = convert(read_collections(exported), [1, 2], a.rows.tolist(), cols=a.cols.tolist())
            self.assertEqual(a.digest(), b.digest())

    def test_public_guides_roundtrip(self):
        root = Path(__file__).resolve().parents[1]/"regions"
        tested = 0
        with TemporaryDirectory() as folder:
            out = Path(folder)/"collections.json"
            for rel in ("first/guides.json", "second/curves.json"):
                for r in json.loads((root/rel).read_bytes()).values():
                    g = Guides(r["rows"], r["cols"], r["xyz"])
                    out.write_text(json.dumps(to_collections(g)))
                    grouped = read_collections(out)
                    back = convert(grouped, list(grouped), r["rows"], cols=r["cols"])
                    self.assertEqual(back.digest(), g.digest())
                    tested += 1
        self.assertEqual(tested, 13)


if __name__ == "__main__":
    unittest.main()
