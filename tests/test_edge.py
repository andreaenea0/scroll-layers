"""CLI contract and edge extraction in each outward direction."""
import io
import json
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from scroll_layers.cli import _spacing, main
from scroll_layers.edge import read_edge, rim
from scroll_layers.tifxyz import write_tifxyz, read_tifxyz


def patch():
    z, x = np.mgrid[:23, :23]
    grid = np.stack((x*20.+24., z*0.+44., z*20.+36.), axis=-1)
    return grid, np.ones(z.shape, bool)


class TestEdge(unittest.TestCase):
    def test_sides(self):
        coords, mask = patch()
        for side, axis, sign in (("bottom", 2, 1), ("top", 2, -1),
                                 ("left", 0, -1), ("right", 0, 1)):
            e = rim(coords, mask, side=side)
            p, v = e.prompt(40)
            self.assertTrue((v[:, axis] == sign*20.).all())
            self.assertEqual(p[0, axis], coords[0 if sign < 0 else -1, 0 if sign < 0 else -1, axis])
            np.testing.assert_array_equal(np.linalg.norm(np.diff(p, axis=0), axis=1), 60.)
            with self.assertRaises(ValueError):
                e.prompt(81.)

    def test_missing_and_unused_lines(self):
        p, mask = patch()
        mask[6, 8] = False
        with self.assertRaises(ValueError):
            rim(p, mask, index=7)
        e = rim(p, mask, index=5, start=1, stop=21)
        x, v = e.prompt()
        p[6:] = np.nan
        b, d = rim(p, mask, index=5, start=1, stop=21).prompt()
        np.testing.assert_array_equal(b, x)
        np.testing.assert_array_equal(d, v)
        with self.assertRaises(ValueError):
            rim(p, mask, index=0, side="bottom")
        with self.assertRaises(ValueError):
            rim(p, mask, index=4, side="diagonal")
        with self.assertRaises(ValueError):
            rim(p, mask, index=4, start=-1)
        p[4, 5] += 140.
        with self.assertRaises(ValueError):
            rim(p, mask, index=4)

    def test_scale_from_native_name(self):
        url = "https://example.net/acquisition/volumes/20250309000000-9.362um-test.zarr/0"
        self.assertAlmostEqual(_spacing(url, None), 9.362)
        with self.assertRaises(ValueError):
            _spacing(url, 8.64)
        self.assertIsNone(_spacing("", None))
        with self.assertRaises(ValueError):
            _spacing("", 0)

    def test_npy_to_tifxyz(self):
        coords, mask = patch()
        with TemporaryDirectory() as path, redirect_stdout(io.StringIO()):
            root = Path(path)
            source, out = root/"source", root/"out"
            write_tifxyz(source, coords[:2], mask[:2], pitch=(20., 20.))
            e = read_edge(source, side="bottom")
            self.assertAlmostEqual(e.arc[-1], 440.)
            prompts = root/"edge.json"
            self.assertEqual(main(["seed", "--rim", str(source), "--out", str(prompts)]), 0)
            z, y, x = np.ogrid[:320, :96, :448]
            block = 82.+60.*np.exp(-.5*((y-44.)/2.)**2)+1.2*np.sin(z+x*.6)
            volume = root/"volume.npy"
            np.save(volume, block.astype(np.uint8))
            args = ["trace", "--volume", str(volume), "--prompt", str(prompts),
                    "--out", str(out), "--voxel-um", "9.362"]
            self.assertEqual(main(args), 0)
            xyz, ok, meta = read_tifxyz(out)
            self.assertTrue(ok.all())
            self.assertGreater(meta["area_cm2"], .07)
            self.assertEqual(meta["trace"]["seed_xyz"], json.loads(prompts.read_bytes())["seed"])
            self.assertLess(float(np.max(abs(xyz[..., 1]-44.))), 1.)
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main(args)
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main(["trace", "--volume", str(volume), "--rim", str(source),
                      "--index", "0", "--out", str(root/"bad")])


if __name__ == "__main__":
    unittest.main()
