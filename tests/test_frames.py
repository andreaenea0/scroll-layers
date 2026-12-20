"""VC3D coordinates, conflicting frames, and separately exported objects."""
from contextlib import redirect_stdout, redirect_stderr
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from scroll_layers.cli import main
from scroll_layers.frames import convert_group, merge, native_frame
from scroll_layers.points import convert, read_collections, to_collections
from scroll_layers.span import Guides
from scroll_layers.tifxyz import read_tifxyz
from tests.test_span import anchors, scene


VOL = "research-volume-0001"


class Frames(unittest.TestCase):
    def test_conflicts_and_invalid_units(self):
        for factor in (True, 0, "4", -3, np.nan, np.inf, 1.e-322):
            with self.assertRaises((ValueError, OverflowError)):
                merge({"scale_factor": factor})
        valid = dict(volume_uuid=VOL, scale_factor=2)
        for obj in (dict(volume_uuid="other"), dict(scale_factor=.5), dict(volume_uuid=""),
                    dict(coordinates={"extra": 0}), dict(coordinates=None)):
            with self.assertRaises(ValueError):
                merge({"coordinates": valid}, obj)
        self.assertEqual(merge({"coordinates": {"scale_factor": 2}}, {"volume_uuid": VOL}), valid)
        with self.assertRaises(ValueError):
            native_frame(valid, VOL)
        with self.assertRaises(ValueError):
            native_frame(dict(volume_uuid=VOL, scale_factor=1), None)

    def test_repeated_collection_ids_across_files(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            root = Path(tmp)
            g = anchors()
            docs = to_collections(g)
            paths = []
            for i, (row, factor) in enumerate(zip(docs["collections"].values(), (2., .25, 4.))):
                path = root/f"{i}.json"
                for point in row["points"].values():
                    point["p"] = [c*factor for c in point["p"]]
                row["coordinates"] = {"scale_factor": factor}
                obj = {"vc_pointcollections_json_version": "1", "collections": {"1": row},
                       "coordinates": {"volume_uuid": VOL}}
                path.write_text(json.dumps(obj))
                paths.append(str(path))
            dest = root/"guides.json"
            cmd = ["points", "--exports", *paths, "--rows", "7", "10", "13", "--cols",
                   "22", "25", "28", "31", "--out", str(dest)]
            for option in (["--ids", "1", "2"], ["--volume-id", "other"], ["--units-per-voxel", "1"]):
                with self.assertRaises(SystemExit):
                    main(cmd+option)
                self.assertFalse(dest.exists())
            self.assertEqual(main(cmd), 0)
            self.assertEqual(Guides.read(dest).digest(), g.digest())
            frame = {"volume_uuid": VOL, "scale_factor": 1}
            self.assertEqual(json.loads(dest.read_bytes())["coordinates"], frame)
            parent = root/"again.json"
            main(["export-points", "--anchors", str(dest), "--out", str(parent)])
            values = read_collections(parent)
            self.assertEqual(values[1]["coordinates"], frame)
            copy = convert(values, list(values), g.rows, cols=g.cols)
            np.testing.assert_array_equal(copy.xyz, g.xyz)
            volume = root/"ct.npy"
            np.save(volume, scene())
            target = root/"mesh.tifxyz"
            inspect = root/"review.json"
            cmd = ["span", "--anchors", str(dest), "--volume", str(volume),
                   "--out", str(target), "--review-points", str(inspect)]
            for wrong in ([], ["--volume-id", "other"]):
                with self.assertRaises(SystemExit):
                    main(cmd+wrong)
                self.assertFalse(target.exists())
            self.assertEqual(main(cmd+["--volume-id", VOL]), 0)
            self.assertEqual(read_tifxyz(target)[2]["coordinates"], frame)
            self.assertEqual(read_collections(inspect)[1]["coordinates"], frame)

    def test_volume_match_is_not_implied_by_shape(self):
        rows = {int(i): v for i, v in to_collections(anchors())["collections"].items()}
        for i, r in rows.items():
            r.update(volume_uuid=VOL+str(i), scale_factor=1)
        with self.assertRaises(ValueError):
            convert(rows, list(rows), [7, 10, 13])
        rows[1]["coordinates"] = {"volume_uuid": "different"}
        with self.assertRaises(ValueError):
            convert_group(rows[1])

    def test_unbound_exports_need_declared_context(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            root = Path(tmp)
            g = anchors()
            files = []
            for i, obj in to_collections(g)["collections"].items():
                f = root/(i+".json")
                f.write_text(json.dumps({"vc_pointcollections_json_version": "1",
                                         "collections": {"1": obj}}))
                files.append(str(f))
            out = root/"r.json"
            cmd = ["points", "--exports", *files, "--rows", "7", "10", "13", "--out", str(out)]
            for add in ([], ["--volume-id", VOL], ["--units-per-voxel", "1"]):
                with self.assertRaises(SystemExit):
                    main(cmd+add)
                self.assertFalse(out.exists())
            self.assertEqual(main(cmd+["--volume-id", VOL, "--units-per-voxel", "1"]), 0)
            np.testing.assert_array_equal(Guides.read(out).xyz, g.xyz)


if __name__ == "__main__":
    unittest.main()
