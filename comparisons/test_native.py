"""Offline recovery, CT integrity and quota tests. Every network call is mocked."""
import contextlib
import io
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from urllib.error import HTTPError

import batch
import native
import hashlib
import tempfile
from pathlib import Path

import numpy as np


PublicScan, sources, *_ = batch.project_modules()
URL = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0000/volumes/100-test.zarr"
ID = "PHerc0000-x00184-y00002-z00016"


class FakePipeline:
    def __init__(self, xyz):
        self.xyz = xyz
        self.calls = []

    def step(self, reader, points, advance, name):
        self.calls.append(name)
        np.testing.assert_array_equal(points, self.xyz[0, ::6])
        np.testing.assert_array_equal(advance, [[0., 2., 0.]] * 7)
        tile = reader.read_region((16, 2, -2), (1, 1, 6))
        np.testing.assert_array_equal(tile.ravel(), [0, 0, 5, 6, 7, 8])

    def baseline(self, reader, points, advance, *, threshold, steps):
        self.step(reader, points, advance, "villa")
        if threshold != .5 or steps != 12:
            raise AssertionError("Unexpected baseline")
        return self.xyz[:1], np.ones((1, 37))

    def extend(self, reader, points, advance, *, mode):
        self.step(reader, points, advance, mode)
        mask = np.ones(self.xyz.shape[:2], dtype=bool)
        mask[7:] = False
        keep = np.ones_like(mask) if mode == "accepted" else mask
        return SimpleNamespace(xyz=self.xyz, keep=keep, refit_keep=mask)


class Response(io.BytesIO):
    status = 200

    def __init__(self, url, data):
        super().__init__(data)
        self.url = url

    def geturl(self):
        return self.url


class NativeTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(dir=batch.snapshot.ROOT)
        self.addCleanup(tmp.cleanup)
        self.root = root = Path(tmp.name)
        self.cache = cache = root / "data"
        path = cache / "volumes/PHerc0000/100-test.zarr/0"
        path.mkdir(parents=True)
        self.raw = path / "0.0.0"
        # One physical 2 MiB tile, shared across the synthetic volume.
        tile = np.broadcast_to(np.arange(128, dtype=np.uint8)+5, (128, 128, 128))
        self.raw.write_bytes(tile.tobytes())
        for y in range(2):
            for x in range(3):
                if x or y:
                    (path / f"0.{y}.{x}").hardlink_to(self.raw)
        shape = [32, 245, 372]
        metadata = dict(zarr_format=2, chunks=[128]*3, dtype="|u1", order="C", shape=shape,
                        fill_value=0, compressor=None, filters=None, dimension_separator="/")
        batch.write_json(path / ".zarray", metadata)
        y, x = np.indices((123, 185))
        plane = np.stack((2*x, 2*y, 0*x+16), axis=-1).astype("<f4")
        grid = plane.swapaxes(0, 1).copy()
        self.xyz = plane[1::10, 2::5].copy()
        self.pipe = FakePipeline(self.xyz)
        (cache / "reference").mkdir()
        self.ref = cache / "reference" / (ID + ".npy")
        np.save(self.ref, grid, allow_pickle=False)
        self.site = dict(heading=0, row=1, lo=2, hi=183, volume_url=URL, scroll="PHerc0000",
                         seed=self.xyz[0, ::6].tolist(), advance=[[0., 2., 0.]]*7,
                         grid_sha256=hashlib.sha256(grid).hexdigest())
        batch.write_json(cache / "starts.json", {"starts": {ID: self.site},
                         "scans": {"PHerc0000": dict(shape_zyx=shape, level0_url=URL+"/0")}})
        batch.write_json(root / "ids.json", [ID])
        self.args = ["--cache", str(cache), "--ids", str(root/"ids.json"), "--out", str(root/"trial")]
        self.out = root/"trial"
        self.scan = PublicScan(URL, cache, workers=1)
        inference = SimpleNamespace(connected_keep=lambda conf, threshold: conf > threshold)
        self.enterContext(patch.object(batch, "session", return_value=(self.pipe, inference)))
        self.enterContext(patch("socket.socket.connect", side_effect=AssertionError("Network I/O")))
        self.enterContext(contextlib.redirect_stdout(io.StringIO()))
        self.manifest = self.cache / "starts.json"
        doc = batch.read_json(self.manifest)
        doc["atlas_commit"] = sources.ATLAS_REVISION
        key = ID.replace("00184", "00185")
        doc["starts"][key] = self.site
        (self.ref.parent / (key+".npy")).hardlink_to(self.ref)
        self.manifest.write_bytes(batch.encoded(doc))
        self.enterContext(patch.object(batch, "OFFICIAL", batch.snapshot.sha(self.manifest)))
        self.enterContext(patch.object(native.shutil, "disk_usage",
                                       return_value=SimpleNamespace(free=20*2**30)))
        self.builder = self.enterContext(patch.object(native, "build_opener"))
        self.get = self.builder.return_value.open
        self.original = self.raw.read_bytes()
        self.pin_new = ["--fetch-ct", "--max-new", "1"]
        self.args_all = self.args[:]
        begin = self.args_all.index("--ids")
        self.args_all[begin:begin+2] = ["--all"]

    def test_offline_resume_and_cli(self):
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            native.main(self.args + ["--fetch-ct"])
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            native.main(self.args + ["--max-new", "5"])
        self.assertTrue(native.main(self.args))
        self.assertTrue(native.main(self.args))
        self.assertEqual(self.pipe.calls, ["villa", "accepted"])
        self.builder.assert_not_called()
        self.assertTrue((self.out/"report"/"run.json").is_file())
        rows = batch.read_json(self.out/"report"/"scores.json")[ID]
        self.assertEqual(rows["villa"]["coverage"], 0.)
        self.assertEqual(rows["accepted"]["reverse"], 168)
        self.assertEqual(rows["refit"]["coverage"], 6/16)
        with self.assertRaisesRegex(ValueError, "Different selection"):
            native.main(self.args_all)
        with self.assertRaisesRegex(ValueError, "Different selection"):
            native.main(self.args + ["--time-refit"])
        self.assertEqual(self.raw.read_bytes(), self.original)

    def test_download_only_missing_then_resume(self):
        # The existing hard-linked files represent the old CT cache.
        self.raw.rename(self.root/"old.block")
        second = self.raw.with_name("0.0.1")
        second.rename(self.root/"old.second")
        with self.assertRaisesRegex(FileNotFoundError, "Offline mode"):
            native.main(self.args_all)
        self.builder.assert_not_called()
        self.pipe.calls.clear()
        fn = self.pipe.step
        def step(reader, *args):
            fn(reader, *args)
            if len(self.pipe.calls) > 2:
                reader.read_region((16, 2, 128), (1, 1, 2))
        self.pipe.step = step
        self.get.side_effect = lambda url, timeout: Response(url, self.original)
        self.assertFalse(native.main(self.args_all + self.pin_new))
        self.assertEqual(self.get.call_count, 1)
        self.assertEqual(self.get.call_args.args[0], URL+"/0/0/0/0")
        self.assertEqual(len(list((self.out/"records").iterdir())), 1)
        self.assertFalse((self.out/"report").exists())
        self.assertFalse(second.exists())
        self.assertTrue(native.main(self.args_all + self.pin_new))
        self.assertEqual(self.get.call_count, 2)
        self.assertEqual(self.get.call_args.args[0], URL+"/0/0/0/1")
        self.assertEqual(len(self.pipe.calls), 5)
        for key in ["old.block", "old.second"]:
            self.assertEqual((self.root/key).read_bytes(), self.original)
        self.assertEqual(len(batch.read_json(self.out/"report"/"scores.json")), 2)
        self.assertEqual(self.raw.read_bytes(), self.original)
        self.assertTrue(native.main(self.args_all))
        self.assertEqual(len(self.pipe.calls), 5)

    def test_non_success_and_bad_local_data(self):
        self.raw.rename(self.root/"old")
        self.get.side_effect = lambda url, timeout: Response(url, b"short")
        with self.assertRaisesRegex(ValueError, "Wrong native CT length"):
            native.main(self.args + self.pin_new)
        self.assertFalse(self.raw.exists())
        self.get.side_effect = HTTPError("mock", 403, "denied", {}, None)
        with self.assertRaises(HTTPError):
            native.main(self.args + self.pin_new)
        self.assertFalse(self.raw.exists())
        self.raw.write_bytes(b"partial")
        with self.assertRaisesRegex(ValueError, "Bad raw block"):
            native.main(self.args + self.pin_new)
        self.assertEqual(self.raw.read_bytes(), b"partial")
        self.assertEqual(self.get.call_count, 2)
        with self.assertRaisesRegex(ValueError, "Concurrent cache entry"):
            native.publish(self.raw, b"different")
        self.assertEqual(self.raw.read_bytes(), b"partial")

    def test_shared_attempt_and_disk_limits(self):
        self.raw.rename(self.root/"old")
        with patch.object(native.shutil, "disk_usage", return_value=SimpleNamespace(free=100)):
            self.assertFalse(native.main(self.args + self.pin_new))
        self.get.assert_not_called()
        self.get.side_effect = HTTPError("mock", 503, "busy", {}, None)
        with patch.object(native.time, "sleep"):
            self.assertFalse(native.main(self.args + self.pin_new))
        self.assertEqual(self.get.call_count, 1)  # Retries consume budget.
        self.assertFalse(self.raw.exists())
        owner = native.Fetch(self.root, self.root, 1, 1024, batch.CLOCK()+30)
        other = native.Fetch(self.root, self.root, 1, 1024, batch.CLOCK()+30)
        self.get.side_effect = HTTPError("mock", 404, "absent", {}, None)
        data, status = owner.request(self.scan.base, "0.0.0", self.root)
        self.assertEqual(status, 404)
        self.assertEqual(data, bytes(native.RAW))
        with self.assertRaisesRegex(native.Pause, "request limit"):
            other.request(self.scan.base, "0.0.1", self.root)
        self.assertEqual(self.get.call_count, 2)

    def test_resumable_scoring_and_checksum(self):
        with patch.object(batch, "score_one", side_effect=native.Pause("time limit")):
            self.assertFalse(native.main(self.args))
        self.assertEqual(len(self.pipe.calls), 2)
        self.assertTrue(native.main(self.args))
        self.assertEqual(len(self.pipe.calls), 2)
        with (self.out/"records"/ID/"grid.npz").open("ab") as stream:
            stream.write(b"altered")
        with self.assertRaisesRegex(ValueError, "Broken record"):
            native.main(self.args)
        with self.assertRaisesRegex(native.Pause, "time limit"):
            native.remaining(batch.CLOCK()-1)

    def test_partitioning_with_serial_mock_workers(self):
        # Exercise the two job descriptions on a single thread, without spawning Torch.
        with patch.object(native, "ProcessPoolExecutor") as pool:
            pool.return_value.__enter__.return_value.map.side_effect = map
            self.assertTrue(native.main(self.args_all + ["--jobs", "2"]))
        self.assertEqual(self.pipe.calls, ["villa", "accepted", "accepted", "villa"])
        info = batch.read_json(self.out/"report"/"measurements.json")
        self.assertEqual(len({entry["worker"] for entry in info.values()}), 2)

    def test_interleaving_and_short_stratum(self):
        sites = {str(i): {"scroll": str(i % 7)} for i in range(7*64) if i % 7 or i//7 < 55}
        order = native.all_ids(sites)
        self.assertEqual(len(order), 439)
        self.assertEqual(set(order), set(sites))
        self.assertEqual([sites[k]["scroll"] for k in order[:7]], list("0123456"))

    def test_panel_data_can_read_native_records(self):
        from bench import panel_data, run
        self.assertTrue(native.main(self.args + ["--time-refit"]))
        trial = self.root/"candidate"
        (trial/"predictions").mkdir(parents=True)
        grid = self.xyz.astype(float)
        valid = np.ones(grid.shape[:2], dtype=bool)
        deviation = np.zeros_like(valid, dtype=float)
        prompt = sources.prompts({ID: self.site})[ID]
        identity = run._identity(prompt, run.digest(run.sources_sha()))
        np.savez(trial/"predictions"/(ID+".npz"), xyz=grid, valid=valid, disagreement=deviation,
                 geometry=run._array_hash(grid, valid, deviation), limit=17.5, identity=identity,
                 ct="synthetic", blocks=1, load_seconds=0., solve_seconds=0., cpu_seconds=0.)
        with patch.object(sources, "protocol", return_value=(batch.read_json(self.manifest), {})):
            panel = panel_data.prepare(self.cache, trial, ID, self.out)
        self.assertEqual(list(panel["grids"]), ["ATLAS reference", "Villa 0.50", "CT accept", "Scroll Layers"])
        self.assertEqual(panel["metrics"]["Villa 0.50"]["coverage"], 0.)
        self.assertEqual(panel["metrics"]["CT accept"]["coverage"], 1.)
        self.assertEqual(panel["metrics"]["Scroll Layers"]["coverage"], 1.)

    def test_source_pins_and_checkpoint_patch(self):
        import snapshot
        origin = snapshot.SOURCES
        scoring = snapshot.SCORING
        def fake(url, timeout):
            if url.startswith(snapshot.RAW):
                name = url.removeprefix(snapshot.RAW)
                data = (origin/name).read_bytes()
                if name.endswith("/sheets/checkpoint.py"):
                    data = data.replace(b"weights_only=True", b"weights_only=False")
            elif url.startswith(snapshot.HF+"eval/scoring/"):
                data = (scoring/url.split("/")[-1]).read_bytes()
            else:
                raise ValueError(url)
            return Response(url, data)
        with patch.object(snapshot, "SOURCES", self.root/"villa"), \
                patch.object(snapshot, "SCORING", self.root/"scores"), \
                patch.object(snapshot.urllib.request, "build_opener") as opener:
            opener.return_value.open.side_effect = fake
            with self.assertRaisesRegex(ValueError, "Missing file"):
                snapshot.verify_sources()
            self.assertEqual(opener.call_count, 0)
            self.assertEqual(snapshot.verify_sources(fetch=True), 55)
            self.assertEqual(opener.call_count, 57)
            (snapshot.SCORING/"front_seed.py").write_bytes(b"damaged")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                snapshot.verify_sources(fetch=True)
            self.assertEqual(opener.call_count, 57)


if __name__ == "__main__":
    unittest.main()
