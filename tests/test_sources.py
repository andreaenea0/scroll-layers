"""Offline tests using synthetic grids and miniature release fixtures."""

import hashlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np

from bench import sources
from bench.development import _geometry, development


KEY = "PHerc1203-x00123-y00300-z00042"
VOLUME = sources._S3 + "PHerc1203/volumes/20250820131727-9.362um-1.2m-113keV-masked.zarr"
SHARD = "data/train-00000-of-00018.parquet"


def _file(name, raw):
    return sources._File(name, "https://huggingface.co/example/" + name, len(raw),
                         hashlib.sha256(raw).hexdigest())


class _Reply(io.BytesIO):
    status = 200

    def geturl(self):
        return "https://huggingface.co/example"


class TestSources(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        x, y = np.indices((182, 4))
        self.grid = np.stack((10 + 2*x, 20 + 2*y, 30 + 0*x), axis=-1).astype("<f4")
        self.site = dict(
            scroll="PHerc1203", atlas_parquet=SHARD, atlas_row=4, heading=0,
            row=1, lo=1, hi=182, volume_url=VOLUME,
            grid_sha256=hashlib.sha256(self.grid.tobytes()).hexdigest(),
            seed=[[12 + 60*k, 22, 30] for k in range(7)], advance=[[0, 2, 0]] * 7,
        )

    def test_prompts_are_detached(self):
        out = sources.prompts({KEY: self.site})[KEY]
        self.assertEqual(set(out), {"volume_url", "seed", "advance"})
        out["seed"][0][0] = 100
        out["advance"][1][1] = 100
        self.assertEqual(self.site["seed"][0][0], 12)
        self.assertEqual(self.site["advance"][1][1], 2)

    def test_reject_unsafe_identifiers_and_urls(self):
        for key in ("../" + KEY, "/tmp/" + KEY, KEY + "/a", KEY + "\n", KEY + "\\file"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                sources.reference(self.root, key, self.site)
        for volume in (VOLUME + "?file=1", VOLUME.replace("/volumes/", "/volumes/../"),
                       VOLUME.replace("PHerc1203", "PHerc0841"), "https://example.com/a.zarr"):
            with self.subTest(volume=volume), self.assertRaises(ValueError):
                sources.prompts({KEY: dict(self.site, volume_url=volume)})
        with patch.object(sources, "urlopen") as network:
            with self.assertRaises(ValueError):
                bad = dict(self.site, atlas_parquet="../../outside")
                sources.prepare(self.root, {KEY: bad}, fetch=True)
            network.assert_not_called()

    def test_offline_by_default(self):
        with patch.object(sources, "urlopen") as network:
            with self.assertRaises(FileNotFoundError):
                sources.protocol(self.root)
            with self.assertRaises(FileNotFoundError):
                sources.prepare(self.root, {KEY: self.site})
            network.assert_not_called()

    def test_cache_integrity_and_atomic_fetch(self):
        spec = _file("mini", b"exact")
        for bad in (b"short"[:3], b"extra!", b"wrong"):
            with patch.object(sources, "urlopen", return_value=_Reply(bad)):
                with self.assertRaises(ValueError):
                    sources._obtain(self.root, spec, True)
            self.assertEqual(list(self.root.iterdir()), [])
        with patch.object(sources, "urlopen", return_value=_Reply(b"exact")):
            path = sources._obtain(self.root, spec, True)
        self.assertEqual(sources._obtain(self.root, spec, False).read_bytes(), b"exact")
        path.write_bytes(b"wrong")
        with self.assertRaises(ValueError):
            sources._obtain(self.root, spec, False)

    def test_reference_and_cached_prepare(self):
        sources._store(self.root, KEY, self.site, self.grid)
        with patch.object(sources, "_parquet") as reader, patch.object(sources, "urlopen") as fetch:
            sources.prepare(self.root, {KEY: self.site}, fetch=True)
            reader.assert_not_called()
            fetch.assert_not_called()
        np.testing.assert_array_equal(sources.reference(self.root, KEY, self.site), self.grid)
        self.site["seed"][1][2] += 5
        with self.assertRaises(ValueError):
            sources.prepare(self.root, {KEY: self.site})
        path = self.root / "reference" / (KEY + ".npy")
        bad = self.grid.copy()
        bad[0, 0, 2] += 1
        np.save(path, bad)
        with self.assertRaises(ValueError):
            sources.reference(self.root, KEY, self.site)
        np.save(path, np.array([None]))
        with self.assertRaises(ValueError):
            sources.reference(self.root, KEY, self.site)

    def test_symlinks_are_rejected(self):
        link = self.root / "reference"
        try:
            link.symlink_to(self.root, target_is_directory=True)
        except OSError:
            self.skipTest("Symlinks not available on this filesystem")
        with self.assertRaises(ValueError):
            sources.prepare(self.root, {KEY: self.site})

    def test_partial_prepare_reads_only_selected_shard(self):
        spec = _file("mini.parquet", b"test")
        (self.root / spec.name).write_bytes(b"test")
        patches = [(4, KEY, VOLUME, self.grid)]
        with patch.dict(sources._SHARDS, {SHARD: spec}), patch.object(
            sources, "_patches", return_value=patches
        ) as read:
            sources.prepare(self.root, {KEY: self.site})
            read.assert_called_once_with(self.root / spec.name, {4: KEY})
        np.testing.assert_array_equal(sources.reference(self.root, KEY, self.site), self.grid)

    def test_two_protocol_files_are_verified(self):
        ids = {str(i): {} for i in range(439)}
        manifest = dict(atlas_repo="Qualzz20/ATLAS-15k", atlas_commit=sources.ATLAS_REVISION,
                        train_scrolls=["A"], test_scrolls=["B"], starts=ids)
        scores = {"results": ids}
        docs = []
        for name, value in (("starts.json", manifest), ("scores1.json", scores)):
            raw = json.dumps(value).encode()
            docs.append(_file(name, raw))
            (self.root / name).write_bytes(raw)
        with patch.object(sources, "_DOCUMENTS", docs):
            self.assertEqual(sources.protocol(self.root), (manifest, scores))
            (self.root / "scores1.json").write_bytes(b"{}")
            with self.assertRaises(ValueError):
                sources.protocol(self.root)

    def test_development_selection(self):
        x, y = np.indices((200, 200))
        grid = np.stack((10 + 2*x, 20 + 2*y, 30 + 0*x), axis=-1).astype("<f4")
        site = _geometry(grid, KEY)
        self.assertEqual((site["row"], site["lo"], site["hi"]), (41, 7, 188))
        self.assertEqual(site, _geometry(grid.copy(), KEY))
        np.testing.assert_allclose(np.linalg.norm(np.diff(site["seed"], axis=0), axis=1), 60)
        self.assertIsNone(_geometry(grid[:140], KEY))
        self.assertIsNone(_geometry(np.full_like(grid, -1), KEY))

    def test_six_scroll_selection_is_ranked_and_disjoint(self):
        names = [f"PHerc00{n:02d}" for n in range(6)]
        metadata = {"train_scrolls": names[::-1], "test_scrolls": ["PHerc9999"], "starts": {}}
        keys = [f"{s}-x{n:05d}-y100-z200" for n in range(65) for s in names]
        mock_reader = MagicMock()
        reader = mock_reader.return_value.ParquetFile.return_value.__enter__.return_value
        reader.read.return_value.to_pydict.return_value = {
            "id": keys, "scroll": [k.split("-")[0] for k in keys],
        }
        expected = []
        excluded = set()
        for scroll in names:
            order = sorted((k for k in keys if k.startswith(scroll + "-")),
                           key=lambda k: hashlib.sha256(("dev0"+k).encode()).digest())
            excluded.update(order[:8])
            expected.extend(order[8:38])

        def fake_batch(path, wanted):
            self.assertEqual(len(wanted), 360)
            for idx in sorted(wanted):
                yield idx, keys[idx], "synthetic", self.grid

        def select(grid, key):
            return None if key in excluded else {}

        with patch.object(sources, "protocol", return_value=(metadata, {})), \
                patch.object(sources, "_parquet", mock_reader), \
                patch.object(sources, "_SHARDS", {SHARD: _file("mini.parquet", b"tiny")}), \
                patch.object(sources, "_obtain", return_value=self.root / "mini.parquet"), \
                patch.object(sources, "_patches", side_effect=fake_batch), \
                patch.object(sources, "_store") as stored, \
                patch("bench.development._geometry", side_effect=select):
            selection = development(self.root)
        self.assertEqual(list(selection), expected)
        self.assertEqual(stored.call_count, 180)

    def test_parquet_round_trip_when_available(self):
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError:
            self.skipTest("Install pyarrow to run the real parquet reader test")
        record = {"id": [KEY], "scroll": ["PHerc1203"], "scan": [VOLUME + "/0"]}
        for i, k in enumerate("xyz"):
            record[k] = [self.grid[..., i].tolist()]
        path = self.root / "one.parquet"
        pq.write_table(pa.table(record), path)
        sample, = sources._patches(path, {0: KEY})
        np.testing.assert_array_equal(sample[3], self.grid)
        with self.assertRaises(ValueError):
            list(sources._patches(path, {1: KEY}))


if __name__ == "__main__":
    unittest.main()
