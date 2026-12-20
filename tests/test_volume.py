"""Offline CT tests, including a non-full-size chunk at a volume boundary."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from scroll_layers.volume import PublicScan, blocks_for, local_array, window


URL = ("https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
       "PHerc0001/volumes/20250101111111-9.362um-test.zarr")
META = dict(zarr_format=2, chunks=[128]*3, dtype="|u1", order="C", fill_value=0,
            dimension_separator="/", compressor=None, filters=None, shape=[197, 99, 481])


def starter():
    points = np.column_stack((np.arange(7)*60+60, np.full(7, 45), np.full(7, 28)))
    return points, np.tile((0., 0., 1.), (7, 1))


def mock_ct(url, limit, *, allow_empty=False):
    if url.endswith("/.zarray"):
        return json.dumps(META).encode()
    z, y, x = [int(i) for i in url.split("/")[-3:]]
    if z == 1 and x == 3:
        return None
    return bytes([1+x+4*y+10*z])*128**3


class TestVolume(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_window_cache_and_edges(self):
        p, a = starter()
        with patch("scroll_layers.volume._request", side_effect=mock_ct) as get:
            acq = PublicScan(URL, self.root, fetch=True, workers=2)
            result = acq.window(p, a)
            self.assertEqual(len(result.blocks)+1, get.call_count)
        self.assertEqual(result.image.shape, tuple(META["shape"]))
        self.assertEqual(result.image[196, 98, 480], 0)
        self.assertEqual(result.image[130, 77, 1], 11)
        self.assertEqual(result.image[0, 0, 480], 4)
        repeat = PublicScan(URL+"/0/", self.root).window(p, a)
        self.assertEqual(repeat.sha256, result.sha256)
        self.assertEqual(window(result.image, p, a).sha256, result.sha256)
        z = np.zeros_like(result.image)
        self.assertNotEqual(window(z, p, a).sha256, result.sha256)
        with patch("scroll_layers.volume._request", side_effect=AssertionError):
            with self.assertRaises(FileNotFoundError):
                PublicScan(URL.replace("0001", "0002"), self.root)
            dest = acq._path(result.blocks[1])
            dest.write_bytes(b"bad")
            with self.assertRaises(ValueError):
                acq.window(p, a)

    def test_masked_ct_retains_the_original_origin(self):
        class Volume:
            shape = (1223, 1500, 1100)
            dtype = np.uint8

            def __getitem__(self, slices):
                shape = tuple(s.stop-s.start for s in slices)
                return np.broadcast_to(np.uint8(slices[2].start//128), shape)

        p, a = starter()
        out = window(Volume(), p+[256, 384, 512], a)
        np.testing.assert_array_equal(out.origin, np.min(out.blocks, 0)[::-1]*128)
        self.assertTrue((out.origin > 0).all())
        self.assertEqual(out.image[0, 0, 10], out.origin[0]//128)
        h = hashlib.sha256()
        for key in out.blocks:
            h.update(np.asarray(key, dtype="<i8").tobytes())
            h.update(bytes([key[2]])*128**3)
        self.assertEqual(out.sha256, h.hexdigest())

    def test_local_npy(self):
        f = self.root/"a.npy"
        a = np.arange(60, dtype=np.uint8).reshape((3, 4, 5))
        np.save(f, a)
        np.testing.assert_array_equal(local_array(f), a)
        with self.assertRaises(ValueError):
            local_array(self.root/"missing")

    def test_reject_unsupported_sources_and_incomplete_data(self):
        p, a = starter()
        for url in (URL+"/0/1", URL.replace("https", "http"), URL+"?k=2",
                    URL.replace("test", "../test"), URL.replace(".com/", ".com.example/")):
            with self.assertRaises(ValueError):
                PublicScan(url, self.root)
        for settings in (dict(chunks=[64]*3), dict(fill_value=90), dict(shape=[0]*3),
                         dict(compressor={"id": "blosc"}), dict(filters=[{}])):
            bad = json.dumps(dict(META, **settings)).encode()
            with patch("scroll_layers.volume._request", return_value=bad):
                with self.assertRaises(ValueError):
                    PublicScan(URL, self.root, fetch=True)
        with patch("scroll_layers.volume._request", side_effect=mock_ct):
            scan = PublicScan(URL, self.root, workers=1, fetch=True)
        with self.assertRaises(FileNotFoundError):
            PublicScan(URL, self.root).window(p, a)
        with patch("scroll_layers.volume._request", return_value=b"x"):
            with self.assertRaises(ValueError):
                scan.window(p, a)
        with self.assertRaises(ValueError):
            blocks_for(p, a, [50, 50, 50])
        with self.assertRaises(ValueError):
            window(np.zeros((1, 2, 3), dtype=np.int16), p, a)


if __name__ == "__main__":
    unittest.main()
