"""A new review draft, a VC3D correction and regression guards."""
from contextlib import redirect_stdout, redirect_stderr
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from scroll_layers.cli import main
from scroll_layers.draft_cli import _read
from tests.test_lattice import sample
from tests.test_span import scene, anchors


class Draft(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.volume = self.root/"scan.npy"
        np.save(self.volume, scene())
        self.first = self.root/"source"
        self.second = self.root/"updated"
        self.guide = self.root/"guide.json"
        self.edited = self.root/"edit.json"
        self.create = ["draft", "--anchors", str(self.guide), "--volume", str(self.volume),
                       "--budget", "4", "--out", str(self.first), "--volume-id", "demo"]
        self.revision = ["revise", "--draft", str(self.first), "--edited", str(self.edited),
                         "--volume", str(self.volume), "--out", str(self.second), "--volume-id", "demo"]

    def invoke(self, command):
        log = io.StringIO()
        with redirect_stdout(log):
            self.assertEqual(main(command), 0)
        return json.loads(log.getvalue())

    def fails(self, command):
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            main(command)

    def test_draft_store_identity(self):
        from scroll_layers.store_cli import _draft_source
        self.guide.write_text(json.dumps(sample().record()))
        result = self.invoke(self.create)
        key, positions, mesh = _draft_source(self.first, "demo")
        self.assertEqual((key, mesh), (result["review_uuid"], result["surface_uuid"]))
        self.assertEqual(len(positions), 4)
        with self.assertRaises(ValueError):
            _draft_source(self.first, "other")
        file = self.first/"inspect.json"
        doc = json.loads(file.read_bytes())
        points = doc["collections"]["1"]["points"]
        points["1"], points["2"] = points["2"], points["1"]
        file.write_text(json.dumps(doc))
        with self.assertRaises(ValueError):
            _draft_source(self.first, "demo")
        points["1"], points["2"] = points["2"], points["1"]
        doc["collections"]["1"]["uuid"] = "00000000-0000-4000-8000-000000000001"
        file.write_text(json.dumps(doc))
        with self.assertRaises(ValueError):
            _draft_source(self.first, "demo")

    def test_roundtrip(self):
        self.guide.write_text(json.dumps(sample().record()))
        original = self.invoke(self.create)
        self.assertEqual(original["requests"], 4)
        data, info = _read(self.first)
        original_files = {p.name: p.read_bytes() for p in self.first.iterdir() if p.is_file()}
        self.fails(self.create)
        original_points = json.loads((self.first/"inspect.json").read_bytes())
        self.edited.write_text(json.dumps(original_points))
        self.fails(self.revision)
        edited = original_points["collections"]["1"]["points"]["1"]["p"]
        edited[1] += .75
        self.edited.write_text(json.dumps(original_points))
        result = self.invoke(self.revision)
        self.assertEqual(result["requests"], 4)
        self.assertEqual(result["revision"], 1)
        self.assertTrue(result["changes"][0]["retained"])
        after, next_info = _read(self.second)
        self.assertEqual(next_info["previous"], info["surface_uuid"])
        loc = tuple(info["sites"][0])
        self.assertTrue(after["fixed"][loc])
        np.testing.assert_array_equal(after["xyz"][loc], np.asarray(edited, "<f4"))
        np.testing.assert_array_equal(after["xyz"][data["fixed"]], data["xyz"][data["fixed"]])
        self.assertEqual(original_files, {p.name: p.read_bytes() for p in self.first.iterdir() if p.is_file()})
        self.assertFalse((after["valid"] & ~data["valid"]).any())
        self.fails(self.revision)

    def test_register_and_context(self):
        self.guide.write_text(json.dumps(anchors().record()))
        self.invoke(self.create+["--fit", "register", "--support", "compact"])
        _read(self.first)
        path = self.first/"inspect.json"
        doc = json.loads(path.read_bytes())
        points = doc["collections"]["1"]["points"]
        points["1"]["p"][1] -= .5
        self.edited.write_text(json.dumps(doc))
        self.fails(self.revision[:-1]+["bad"])
        np.save(self.volume, scene()+1)
        self.fails(self.revision)
        self.assertFalse(self.second.exists())
        np.save(self.volume, scene())
        group = doc["collections"]["1"]
        group["uuid"] = "different"
        self.edited.write_text(json.dumps(doc))
        self.fails(self.revision)
        group["uuid"] = json.loads(path.read_bytes())["collections"]["1"]["uuid"]
        del points["2"]
        self.edited.write_text(json.dumps(doc))
        self.fails(self.revision)
        self.assertFalse(self.second.exists())
        (self.first/"working.npz").write_bytes(b"corrupt")
        with self.assertRaises(ValueError):
            _read(self.first)

    def test_no_output_on_empty(self):
        self.guide.write_text(json.dumps(sample().record()))
        np.save(self.volume, np.zeros_like(scene()))
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(self.create), 3)
        self.assertFalse(self.first.exists())


if __name__ == "__main__":
    unittest.main()
