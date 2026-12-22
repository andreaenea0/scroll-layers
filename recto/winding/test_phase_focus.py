# SPDX-License-Identifier: MIT
"""Offline tests for the one-point URL runner."""
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import json

import numcodecs
import numpy as np

from . import ink_phase_focus as f

CT = "s3://vesuvius-challenge-open-data/PHerc0841/volumes/20250821151531-9.366um-1.2m-113keV-masked.zarr"


class TestPublicOneMark(unittest.TestCase):
    def test_ct_offset(self):
        with tempfile.TemporaryDirectory() as root:

            def path(k):
                return Path(root) / ".".join(map(str, k))

            low = np.array([9, 15, 0])
            z, y, x = np.indices((128, 128, 128), dtype="u1", sparse=True)
            for k in f.ink_focus.keys(low, np.full(3, 256)):
                base = np.array(k) * 128
                (
                    (z + int(base[0] % 256) + 3 * (y + int(base[1] % 256)) + 7 * (x + int(base[2] % 256)))
                    % np.uint16(256)
                ).astype("u1").tofile(path(k))
            a = f.cube(SimpleNamespace(_path=path), low)
            i = np.random.default_rng(42).integers(256, size=(2048, 3))
            self.assertTrue(np.array_equal(a[tuple(i.T)], ((i + low) @ [1, 3, 7]) % 256))

    def test_registered_tiles(self):
        shape = [384] * 3
        meta = dict(
            shape=shape,
            chunks=[192] * 3,
            dtype="|u1",
            order="C",
            zarr_format=2,
            dimension_separator="/",
            compressor=dict(id="blosc", cname="zstd"),
        )

        def get(url, limit):
            self.assertIn("/20250821151531-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/", url)
            if url.endswith("/.zarray"):
                return json.dumps(meta).encode()
            self.assertTrue(url.endswith(("/0/0/0", "/1/0/0")))
            return numcodecs.Blosc(cname="zstd").encode(
                np.full(192**3, 37 if url.endswith("/1/0/0") else 0, "u1")
            )

        lo = np.array([188, 42, 19])
        hi = lo + [13, 7, 9]
        with tempfile.TemporaryDirectory() as root:
            with patch.object(f, "_request", side_effect=get):
                m = f.remote_m7(CT, shape, Path(root), True)
                a = m(lo, hi)
                self.assertEqual(a.shape, (13, 7, 9))
                self.assertTrue((a[:4] == 0).all() and (a[4:] == 37).all())
                self.assertEqual(m.info["zero_blocks"], 1)
            with patch.object(f, "_request", side_effect=AssertionError):
                cache = f.remote_m7(CT, shape, Path(root), False)
                self.assertTrue(np.array_equal(cache(lo, hi), a))
                self.assertEqual(cache.info["digest"], m.info["digest"])
                with self.assertRaises(ValueError):
                    f.remote_m7(CT, [384, 384, 385], Path(root), False)
                with self.assertRaises(FileNotFoundError):
                    cache(lo + [0, 192, 0], hi + [0, 192, 0])
                with self.assertRaises(ValueError):
                    cache(lo, hi + [384, 0, 0])


if __name__ == "__main__":
    unittest.main()
