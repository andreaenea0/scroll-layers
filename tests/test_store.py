"""Exercise store publication without modifying or trusting existing databases."""
import errno
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np
import tifffile

from scroll_layers.review import markers, rank
from scroll_layers.store_cli import _collection, _mesh, _new, _publish, package
from scroll_layers.tifxyz import write_tifxyz


class Store(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.surface = self.root/"surface.tifxyz"
        self.markers = self.root/"markers.json"
        self.out = self.root/"trial.vcobj"
        self.volume = "native-test"
        self.coords = dict(volume_uuid=self.volume, scale_factor=1)
        self.ok = np.ones((12, 8), bool)
        self.ok[3:5, 6:] = False
        r, c = np.indices(self.ok.shape)
        self.xyz = np.stack((50+20*c, 40+20*r, 11+c*.25), axis=-1).astype("<f4")
        self.rec = write_tifxyz(self.surface, self.xyz, self.ok, pitch=[20, 20],
                                metadata=dict(coordinates=self.coords))
        self.doc = markers(rank(self.xyz, self.ok, np.ones_like(r)), 45)
        self.doc.update(coordinates=self.coords)
        self.markers.write_text(json.dumps(self.doc))

    def test_validation(self):
        xyz, ok, meta = _mesh(self.surface, self.volume)
        group = _collection(self.markers, self.volume, xyz, ok)
        self.assertEqual(self.doc["collections"]["1"]["points"], group["points"])
        self.assertNotEqual(self.doc["collections"]["1"]["uuid"], group["uuid"])
        with self.assertRaises(ValueError):
            _mesh(self.surface, "other")
        with self.assertRaises(ValueError):
            _collection(self.markers, "other", xyz, ok)
        self.doc["collections"]["1"]["points"]["1"]["p"] = self.xyz[3, 6].tolist()
        self.markers.write_text(json.dumps(self.doc))
        with self.assertRaises(ValueError):
            _collection(self.markers, self.volume, xyz, ok)

    def test_mask_and_sidecars(self):
        path = self.surface/"other.tif"
        path.write_bytes(b"")
        with self.assertRaises(ValueError):
            _mesh(self.surface, self.volume)
        path.unlink()
        tifffile.imwrite(self.surface/"mask.tif", self.ok.astype(np.uint8))
        with self.assertRaises(ValueError):
            _mesh(self.surface, self.volume)

    def test_protect_existing(self):
        with self.assertRaises(ValueError):
            _new(self.markers)
        _new(self.out)
        for end in ("-shm", "-wal", "-journal", ""):
            file = Path(str(self.out)+end)
            file.write_bytes(b"untouched")
            with self.assertRaises(FileExistsError):
                package(self.surface, self.volume, self.out, self.root, self.markers)
            self.assertEqual(file.read_bytes(), b"untouched")
            file.unlink()

    def test_network_destination_is_exclusive(self):
        src = self.root/"input"
        src.write_bytes(b"trial data")
        with mock.patch("os.link", side_effect=OSError(errno.ENOTSUP, "no links")):
            _publish(src, self.out)
            self.assertEqual(self.out.read_bytes(), src.read_bytes())
            with self.assertRaises(FileExistsError):
                _publish(src, self.out)
        self.assertEqual(self.out.read_bytes(), b"trial data")

    def test_failed_import_or_export_never_publishes(self):
        for name in ("vc_object_export", "vc_object_ingest"):
            path = self.root/name
            path.touch()
            path.chmod(0o700)

        def fake(executable, cwd, *args):
            if executable.name.endswith("ingest"):
                (cwd/"packed.vcobj").write_bytes(b"partial")
            else:
                raise OSError("no standalone export")

        with mock.patch("scroll_layers.store_cli._execute", side_effect=fake):
            with self.assertRaisesRegex(OSError, "no standalone"):
                package(self.surface, self.volume, self.out, self.root, self.markers)
        self.assertFalse(self.out.exists())

    @unittest.skipUnless(os.environ.get("VC_OBJECT_BIN"), "optional native vc_object_store integration")
    def test_native(self):
        binaries = Path(os.environ["VC_OBJECT_BIN"])
        rec = package(self.surface, self.volume, self.out, binaries, self.markers)
        self.assertEqual(rec["vertices"], int(self.ok.sum()))
        self.assertNotEqual(rec["surface_uuid"], self.rec["uuid"])
        self.assertEqual(rec["markers"], len(self.doc["collections"]["1"]["points"]))
        with self.assertRaises(FileExistsError):
            package(self.surface, self.volume, self.out, binaries, self.markers)
        other = self.root/"mesh-only.vcobj"
        rec2 = package(self.surface, self.volume, other, binaries)
        self.assertTrue(other.is_file())
        self.assertIsNone(rec2["review_uuid"])
        self.assertNotEqual(rec2["surface_uuid"], rec["surface_uuid"])


if __name__ == "__main__":
    unittest.main()
