"""Blosc-Zstd level zero and interchange with the original raw cache."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from scroll_layers.scan import NativeScan, layout, decode
from scroll_layers.volume import PublicScan
from tests.test_volume import URL, META, mock_ct, starter

try:
    from numcodecs import blosc
except ImportError:
    blosc = None


CODEC = dict(id="blosc", cname="zstd", clevel=3, shuffle=1, blocksize=0)


class NativeCT(unittest.TestCase):
    def test_require_exact_layout(self):
        for codec in ({}, dict(CODEC, shuffle="1"), dict(CODEC, id="other"),
                      dict(CODEC, blocksize=-1), dict(CODEC, cname="other"), "blosc"):
            with self.assertRaises(ValueError):
                layout(json.dumps(dict(META, compressor=codec)))
        for trial in (b"", b"\x00"*16, b"\xff"*256):
            with self.assertRaises(ValueError):
                decode(trial)
        for setting in (dict(order="F"), dict(filters=[{}]), dict(dtype="<u2")):
            with self.assertRaises(ValueError):
                layout(json.dumps(dict(META, compressor=CODEC, **setting)))
        with self.assertRaises(ValueError):
            NativeScan(URL+"?bad", ".")
        with self.assertRaises(ValueError):
            NativeScan(URL, ".", workers=40)

    def test_same_uncompressed_cache(self):
        with tempfile.TemporaryDirectory() as root:
            with patch("scroll_layers.volume._request", side_effect=mock_ct):
                first = PublicScan(URL, root, fetch=True).window(*starter())
            second = NativeScan(URL, root).window(*starter())
            self.assertEqual(second.sha256, first.sha256)

    @unittest.skipIf(blosc is None, "optional Numcodecs reader")
    def test_blosc_decode_bounds(self):
        raw = np.random.default_rng(42).integers(0, 256, 128**3, dtype=np.uint8)
        block = bytes(blosc.compress(raw, b"zstd", 3, 1))
        self.assertEqual(decode(block), raw.tobytes())
        with self.assertRaises(ValueError):
            decode(block[:-1])
        with self.assertRaises(ValueError):
            decode(block[:4]+b"\xff"*4+block[8:])

    @unittest.skipIf(blosc is None, "optional Numcodecs reader")
    def test_blosc_chunks_masks_and_offline(self):
        def answer(url, limit, *, allow_empty=False):
            if url.endswith("/.zarray"):
                return json.dumps(dict(META, compressor=CODEC)).encode()
            raw = mock_ct(url, 128**3, allow_empty=allow_empty)
            if raw is not None:
                return bytes(blosc.compress(np.frombuffer(raw, np.uint8), b"zstd", 3, 1))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with patch("scroll_layers.scan._request", side_effect=answer):
                encoded = NativeScan(URL, root/"compressed", fetch=True).window(*starter())
            with patch("scroll_layers.volume._request", side_effect=mock_ct):
                raw = PublicScan(URL, root/"raw", fetch=True).window(*starter())
            self.assertEqual(encoded.sha256, raw.sha256)
            np.testing.assert_array_equal(raw.image, encoded.image)
            with patch("scroll_layers.scan._request", side_effect=AssertionError):
                self.assertEqual(NativeScan(URL, root/"compressed").window(*starter()).sha256,
                                 encoded.sha256)
                with self.assertRaises(FileNotFoundError):
                    NativeScan(URL, root/"missing")


if __name__ == "__main__":
    unittest.main()
