"""Named CT must survive detaching a seed, extracting guides, and binding local data."""
from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np

from scroll_layers.acquisition import canonical, prompt_url, rim_frame, select
from scroll_layers.cli import main
from scroll_layers.span import _window
from scroll_layers.tifxyz import write_tifxyz


NAME = "20251110000000-9.362um-test.zarr"
URL = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0001/volumes/"+NAME+"/0"
ALIAS = URL.replace(".us-east-1", "").removesuffix("/0")
OTHER = URL.replace("PHerc0001", "PHerc0002")


class Acquisition(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.rim = self.root/"rim.tifxyz"
        self.array = self.root/"ct.npy"
        self.cache = self.root/"cache"
        self.vol = np.arange(24*20*16, dtype=np.uint8).reshape((24, 20, 16))
        np.save(self.array, self.vol)
        self.args = SimpleNamespace(cache=None, volume=str(self.array), fetch=False,
                                    local_copy_of=None, workers=1)

    def mesh(self, **meta):
        y, x = np.indices((7, 23))
        grid = np.stack((x*20.+24., y*0.+44., y*20.+36.), axis=-1)
        write_tifxyz(self.rim, grid, np.ones(y.shape, bool), pitch=(20., 20.), metadata=meta)

    def cache_ct(self):
        path = self.cache/"volumes"/"PHerc0001"/NAME/"0"
        path.mkdir(parents=True)
        meta = dict(zarr_format=2, shape=list(self.vol.shape), chunks=[128]*3, dtype="|u1",
                    compressor=None, fill_value=0, order="C", filters=None, dimension_separator="/")
        (path/".zarray").write_text(json.dumps(meta))
        block = np.zeros((128,)*3, np.uint8)
        block[:24, :20, :16] = self.vol
        block.tofile(path/"0.0.0")
        self.args.cache = self.cache

    def test_named_input_never_opens_arbitrary_local_path(self):
        self.assertEqual(canonical(ALIAS), URL)
        self.assertEqual(prompt_url(dict(volume_url=ALIAS+"/")), URL)
        for t in (str(self.array), None, 1, URL+"/extra", URL.replace("/0", "/2")):
            with self.assertRaises(ValueError):
                prompt_url(dict(volume_url=t))
        self.args.volume = OTHER
        self.args.cache = self.cache
        self.args.fetch = True
        with self.assertRaisesRegex(ValueError, "differs"):
            select(self.args, URL)
        self.assertFalse(self.cache.exists())

    def test_local_copy_requires_deliberate_choice(self):
        with self.assertRaisesRegex(ValueError, "local-copy-of"):
            select(self.args, URL)
        self.args.local_copy_of = OTHER
        with self.assertRaisesRegex(ValueError, "must match"):
            select(self.args, URL)
        self.args.local_copy_of = ALIAS
        err = io.StringIO()
        with redirect_stderr(err):
            scan, name, mode = select(self.args, URL)
        self.assertIn("No voxel comparison", err.getvalue())
        self.assertEqual((name, mode), (URL, "operator-declared"))
        np.testing.assert_array_equal(scan, self.vol)
        self.args.cache = self.cache
        with self.assertRaisesRegex(ValueError, "Remove"):
            select(self.args, URL)

    def test_bytes_and_dimensions_are_checked(self):
        self.cache_ct()
        scan, name, mode = select(self.args, URL)
        self.assertEqual((name, mode), (URL, "cached-blocks"))
        np.testing.assert_array_equal(_window(scan, [(0, 0, 0)]).image, self.vol)
        self.vol[18, 8, 2] ^= 1
        np.save(self.array, self.vol)
        scan, _, _ = select(self.args, URL)
        with self.assertRaisesRegex(ValueError, "differs"):
            _window(scan, [(0, 0, 0)])
        np.save(self.array, self.vol[:-1])
        with self.assertRaisesRegex(ValueError, "dimensions"):
            select(self.args, URL)

    def test_rim_frame_survives_both_detached_inputs(self):
        self.mesh(trace={"level0_url": ALIAS}, coordinates={"volume_uuid": "CT-01", "scale_factor": 1})
        for command, options in (("seed", []), ("guides", ["--rows", "0", "6", "--stop", "22"])):
            dest = self.root/(command+".json")
            args = [command, "--rim", str(self.rim), "--out", str(dest)]+options
            for extra in ([], ["--volume-id", "CT-02"]):
                with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    main(args+extra)
                self.assertFalse(dest.exists())
            with redirect_stdout(io.StringIO()):
                self.assertEqual(main(args+["--volume-id", "CT-01"]), 0)
            data = json.loads(dest.read_bytes())
            self.assertEqual(data["volume_url"], URL)
            self.assertEqual(data["coordinates"]["volume_uuid"], "CT-01")
            output = self.root/(command+".tifxyz")
            check = ["trace", "--prompt"] if command == "seed" else ["span", "--anchors"]
            err = io.StringIO()
            with redirect_stderr(err), self.assertRaises(SystemExit):
                main(check+[str(dest), "--volume", str(self.array), "--volume-id", "CT-01",
                            "--out", str(output)])
            self.assertIn("--local-copy-of", err.getvalue())
            self.assertFalse(output.exists())

    def test_inconsistent_surface_records_fail(self):
        self.mesh(acquisition=URL, trace={"level0_url": OTHER})
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            rim_frame(self.rim, None)


if __name__ == "__main__":
    unittest.main()
