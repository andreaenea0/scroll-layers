"""Two-axis landmark continuation, mask safety and VC3D collection exchange."""

from contextlib import redirect_stdout, redirect_stderr
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from scroll_layers._geometry import quadrilaterals
from scroll_layers.cli import main
from scroll_layers.lattice import Lattice, _keep, _parts, _support, lattice
from scroll_layers.points import convert, read_collections, to_collections
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from tests.test_span import plane, scene


def sample():
    return Lattice([3, 9], [6, 15], plane()[::6, ::9])


class TestLattice(unittest.TestCase):
    def test_bad_landmarks_and_type(self):
        g = sample()
        self.assertEqual(g.shape, (7, 10))
        self.assertFalse(g.xyz.flags.writeable)
        for indices in ([0, 13], [0, 2], [0, 5], [1., 7.], [9, 3]):
            with self.assertRaises(ValueError):
                Lattice(indices, g.cols, g.xyz)
        with self.assertRaises(ValueError):
            Lattice(g.rows, g.cols, np.zeros_like(g.xyz))
        for bad in (np.nan, -1., np.inf):
            p = g.xyz.copy()
            p[0, 1, 0] = bad
            with self.assertRaises(ValueError):
                Lattice(g.rows, g.cols, p)
        with self.assertRaises(ValueError):
            lattice(scene()[:100], g)
        with self.assertRaises(ValueError):
            lattice(scene(), g, max_risk=-1)
        with self.assertRaises(ValueError):
            lattice(scene().astype(float), g)

    def test_trace_and_blank(self):
        g = sample()
        evidence = []
        out = lattice(scene(), g, inspect=lambda a, b: evidence.append((a, b)))
        self.assertTrue(out.faces.all())
        np.testing.assert_array_equal(out.xyz[::6, ::9], g.xyz)
        np.testing.assert_allclose(evidence[0][0], plane(), atol=1.e-6)
        np.testing.assert_array_equal(evidence[0][1], out.xyz)
        self.assertEqual(out.anchors_sha256, g.digest())
        self.assertEqual(set(x["phase"] for x in out.windows),
                         {"row", "column", "cross-row", "cross-column", "refine", "verify"})
        void = lattice(np.zeros_like(scene()), g)
        self.assertFalse(void.valid.any())
        self.assertTrue((void.xyz == -1.).all())

    def test_anchor_must_be_real(self):
        p = plane()
        ok = np.ones(p.shape[:2], dtype=bool)
        ok[:, 4] = False
        anchors = np.zeros_like(ok)
        anchors[1, 1] = True
        mask = _keep(p, p, ok, anchors)
        self.assertTrue(mask[:, :4].all())
        self.assertFalse(mask[:, 4:].any())
        self.assertFalse(_keep(p, p, ok, anchors & False).any())
        self.assertFalse(_keep(p[:, ::-1], p, ok, anchors).any())

    def test_core_boundary_reobserved(self):
        y, x = np.indices((7, 24))
        xyz = np.stack((16.+x*20., 0.*x+35., 16.+20.*y), axis=2)
        scan = np.concatenate((scene(), scene(), scene()), axis=2)
        hits = np.zeros((7, 24), dtype=int)
        for (a, b, c, d), region, inner, keys in _parts(xyz, np.array(scan.shape)):
            np.testing.assert_array_equal(xyz[region][inner], xyz[a:b, c:d])
            hits[a:b, c:d] += 1
        self.assertTrue((hits == 1).all())
        # Column 11 ends the left core. Break only the middle of the
        # cell shared by the two cores without touching either vertex.
        self.assertTrue(_support(scan, xyz, []).all())
        scan[:, :, 245:248] = 0
        kept = quadrilaterals(_support(scan, xyz, []))
        self.assertFalse(kept[:, 11].any())
        self.assertTrue(kept[:, 2].all())
        self.assertTrue(kept[:, 20].all())

    def test_cli_and_vc3d(self):
        with TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            path = Path(tmp)
            data = path/"volume.npy"
            np.save(data, scene())
            src = path/"original.tifxyz"
            write_tifxyz(src, plane(), np.ones((7, 10), bool), pitch=(20., 20.))
            p, q, r, s = [str(path/name) for name in ("clicks.json", "vc.json", "raw.json", "out.tifxyz")]
            self.assertEqual(main(["guides", "--rim", str(src), "--rows", "0", "6", "--stop",
                                   "10", "--lattice", "--out", p]), 0)
            self.assertEqual(main(["export-points", "--anchors", p, "--lattice", "--out", q]), 0)
            self.assertEqual(main(["points", "--file", q, "--ids", "1", "2", "--lattice",
                                   "--rows", "0", "6", "--cols", "0", "9", "--out", r]), 0)
            self.assertEqual(Lattice.read(r).digest(), Lattice.read(p).digest())
            with self.assertRaises(ValueError):
                convert(read_collections(q), [1, 2], [0, 6], lattice=True, resample=9)
            markers = path/"inspect.json"
            cmd = ["span", "--anchors", r, "--fit", "lattice", "--volume", str(data),
                   "--out", s, "--review-points", str(markers)]
            self.assertEqual(main(cmd), 0)
            xyz, valid, metadata = read_tifxyz(s)
            self.assertTrue(valid.all())
            np.testing.assert_array_equal(xyz[::6, ::9], sample().xyz)
            self.assertEqual(len(read_collections(markers)[1]["points"]), 2)
            with self.assertRaises(SystemExit):
                main(cmd)

    def test_public_grid_exchange(self):
        root = Path(__file__).resolve().parents[1]/"regions"
        total = 0
        for path in ("first/guides.json", "second/curves.json"):
            for doc in json.loads((root/path).read_bytes()).values():
                g = Lattice(doc["rows"], doc["cols"][::4], np.array(doc["xyz"])[:, ::4])
                raw = to_collections(g)["collections"]
                groups = {int(k): v for k, v in raw.items()}
                out = convert(groups, list(groups), g.rows, lattice=True, stride=12)
                self.assertEqual(out.digest(), g.digest())
                total += 1
        self.assertEqual(total, 13)


if __name__ == "__main__":
    unittest.main()
