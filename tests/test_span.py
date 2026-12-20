"""Exercise multi-curve recovery, representations and rejection of empty data."""

import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from bench.span_predict import run
from bench.span_score import evaluate
from scroll_layers.cli import main
from scroll_layers.span import Guides, _attach, _bands, _tiles, extract_guides, span
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz


def plane():
    z, x = np.indices((7, 10))
    return np.stack((16.+x*20., 0.*x+35., 16.+20.*z), axis=2)


def anchors():
    return Guides([7, 10, 13], [22, 25, 28, 31], plane()[::3, ::3])


def scene():
    z, y, x = np.ogrid[:155, :71, :216]
    ridge = np.exp(-.5*((y-35.)/2.5)**2)
    return np.uint8(72.+0*x+ridge*(61.+16.*np.cos(z*.65)))


class TestBands(unittest.TestCase):
    def test_guide_data_detached(self):
        points = plane()[::3, ::3].copy()
        g = Guides([0, 3, 6], [0, 3, 6, 9], points)
        points[...] = -1
        self.assertTrue((g.xyz > 0).all())
        self.assertEqual(g.shape, (7, 10))
        self.assertEqual(anchors().shape, g.shape)
        for a, b, q in _bands(anchors()):
            np.testing.assert_allclose(q[::5, ::5], plane()[a:b+1], atol=1e-8)

    def test_reject_incomplete_and_duplicate_samples(self):
        g = anchors()
        bad = g.xyz.copy()
        bad[1, 2] = np.nan
        for rows, cols, p in ((g.rows, g.cols, bad), ([7, 7, 13], g.cols, g.xyz),
                              (g.rows, g.cols, g.xyz[:, :-1]), ([7., 10., 13.], g.cols, g.xyz),
                              (g.rows, [0, 3, 5, 9], g.xyz), (g.rows, g.cols, g.xyz*.01)):
            with self.assertRaises(ValueError):
                Guides(rows, cols, p)
        with self.assertRaises(ValueError):
            span(np.zeros((10, 10, 10), dtype=np.uint8), g)
        with self.assertRaises(ValueError):
            span(scene().astype("f4"), g)
        with self.assertRaises(ValueError):
            span(scene(), g, max_risk=-1)

    def test_non_intersecting_tile_cores(self):
        # Cores share endpoints. Every cell belongs to exactly one core.
        band = np.zeros((11, 5*448+1, 3))
        with patch("scroll_layers.span._keys", return_value=((0, 0, 0),)):
            tiles = list(_tiles(band, (300, 300, 300)))
        self.assertEqual(len(tiles), 2)
        touched = np.zeros(448, int)
        for a, b, left, local, _ in tiles:
            self.assertLessEqual(left, a)
            self.assertGreaterEqual(local.shape[1], 5*(b-left)+1)
            touched[a:b] += 1
        self.assertTrue((touched == 1).all())

    def test_regular_face_and_edge_contact(self):
        p = plane()
        ok = np.ones(p.shape[:2], bool)
        ok[[1, 5]] = False
        keep = _attach(p, p, ok, [0, 6])
        self.assertFalse(keep.any())
        keep = _attach(p, p, ok, [0, 3, 6])
        self.assertTrue(keep[2:5].all())
        self.assertFalse(_attach(p[:, ::-1], p, ok, [0, 3, 6]).any())

    def test_run_preserves_curves_and_tifxyz(self):
        g = anchors()
        arrays, result, _ = run(scene(), g)
        self.assertTrue(result.faces.all())
        np.testing.assert_array_equal(result.xyz[::3, ::3], g.xyz)
        self.assertLess(np.abs(result.xyz[..., 1]-35.).max(), 2.)
        self.assertEqual(len(result.windows), 2)
        self.assertTrue(np.isfinite(result.risk).all())
        table = evaluate(plane(), g, arrays, 9.)
        self.assertEqual(table["solution_components"], 1)
        self.assertEqual(table["methods"]["solution"]["coverage"], 1.)
        self.assertEqual(table["methods"]["forward"]["faces"], 54)
        self.assertEqual(table["methods"]["spline"]["distant"], 0)
        self.assertIsNone(table["methods"]["solution"]["middle_coverage"])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/"result"
            result.save(out, voxel_um=9.)
            xyz, valid, data = read_tifxyz(out)
            np.testing.assert_array_equal(xyz, result.xyz.astype("f4"))
            self.assertTrue(valid.all())
            self.assertEqual(data["span"]["guides_sha256"], g.digest())
            self.assertEqual(data["scale"], [.05, .05])
            with self.assertRaises(FileExistsError):
                result.save(out)

    def test_no_ct_no_bridge(self):
        for value in (0, 98):
            arrays, result, _ = run(np.full_like(scene(), value), anchors())
            self.assertFalse(result.valid.any())
            self.assertTrue((result.xyz == -1).all())
            report = evaluate(plane(), anchors(), arrays, 9.)
            self.assertEqual(report["methods"]["solution"]["coverage"], 0.)
            self.assertIsNone(report["methods"]["solution"]["reverse"])
            with self.assertRaises(ValueError):
                result.save("unused")

    def test_index_file_and_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            data = plane()
            # No interior data at all except two guide rows.
            ok = np.zeros(data.shape[:2], bool)
            ok[[0, -1], ::3] = True
            write_tifxyz(base/"input", data, ok, pitch=(20., 20.))
            with self.assertRaises(ValueError):
                extract_guides(base/"input", [0, 3, 6], [0, 3, 6])
            prompt = base/"g.json"
            np.save(base/"ct.npy", scene())
            with contextlib.redirect_stdout(io.StringIO()):
                main(["guides", "--rim", str(base/"input"), "--rows", "0", "6",
                      "--start", "0", "--stop", "10", "--out", str(prompt)])
            g = Guides.read(prompt)
            np.testing.assert_array_equal(g.xyz, data[::6, ::3])
            args = ["span", "--anchors", str(prompt), "--volume", str(base/"ct.npy"),
                    "--voxel-um", "9", "--out", str(base/"output")]
            with contextlib.redirect_stdout(io.StringIO()) as stream:
                self.assertEqual(main(args), 0)
                record = json.loads(stream.getvalue())
            self.assertEqual(record["faces"], 54)
            self.assertEqual(record["anchors"], 8)
            self.assertEqual(record["guides_sha256"], g.digest())
            self.assertTrue(record["review"])
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main(args)


if __name__ == "__main__":
    unittest.main()
