"""Exercise the edge check on synthetic strips and file exchanges."""
from contextlib import redirect_stdout, redirect_stderr
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy import ndimage as ndi

from scroll_layers.cli import main
from scroll_layers.proposals import _cells, central
from scroll_layers.spot import locations, pick, trim
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz


def grid(n=13):
    y, x = np.indices((n, 37))
    points = np.stack((10.*x+50., np.full_like(x, 100.), 20.*y+40.), axis=-1).astype("f")
    return points, np.ones(points.shape[:2], dtype=bool)


class EdgeCheckTests(unittest.TestCase):
    def test_identical_and_empty(self):
        sites = locations(grid(), grid())
        self.assertEqual(len(sites[0]), 168)
        self.assertTrue(np.allclose(sites[3], 0.))
        self.assertEqual(sites[0][pick(sites)], 9)
        self.assertIsNone(pick(locations(grid(3), grid())))
        other = locations(grid(), grid(1))
        self.assertEqual(other[0][pick(other)], 9)
        self.assertTrue(np.isnan(other[4]).all())

    def test_projection(self):
        a = grid()
        b, ok = grid()
        b[4:, :, 1] += 3.
        sites = locations(a, (b, ok))
        i = np.where((sites[0] == 8) & (sites[1] == 20))[0][0]
        self.assertAlmostEqual(sites[4][i], 3.)
        self.assertAlmostEqual(sites[5][i], 3.)
        b[7:10, 28:31, 1] += 10.
        sites = locations(a, (b, ok))
        self.assertGreaterEqual(sites[1][pick(sites)], 27)

    def test_trim_only_removes_coordinates(self):
        a = grid()
        for row, col in ((4, 4), (7, 18), (9, 31)):
            q, v = trim(a, row, col)
            np.testing.assert_array_equal(q, a[0])
            self.assertTrue(a[1].all())
            self.assertTrue(v[0].all())
            self.assertFalse(v[row:row+2, col:col+2].any())
            self.assertLess(central(q, v), 168)
            faces, n = ndi.label(_cells(q, v))
            self.assertEqual(set(np.unique(faces[0]))-{0}, set(range(1, n+1)))
        self.assertRaises(ValueError, trim, a, 11, 6)

    def test_disconnected_tail(self):
        q, ok = grid()
        ok[7] = False
        p, keep = trim((q, ok), 5, 23)
        self.assertFalse(keep[7:].any())
        self.assertTrue(keep[0].all())

    def test_cli_round_trip(self):
        with TemporaryDirectory() as temp, redirect_stderr(io.StringIO()), redirect_stdout(io.StringIO()):
            root = Path(temp)
            out = root/"decision"
            first, mask = grid(6)
            second, keep = grid()
            write_tifxyz(root/"first", first, mask)
            write_tifxyz(root/"extra", second, keep)
            args = ["check-edge", "--first", str(root/"first"), "--extra", str(root/"extra"),
                    "--out", str(out), "--voxel-um", "8.64"]
            self.assertEqual(main(args), 0)
            q, use, _ = read_tifxyz(out/"candidate.tifxyz")
            np.testing.assert_array_equal(q, second)
            report = json.loads((out/"report.json").read_bytes())
            site = report["marker"]
            y, x = site["row"], site["col"]
            p = json.loads((out/"inspect.json").read_bytes())["collections"]["1"]["points"]["1"]["p"]
            self.assertEqual(p, site["xyz"])
            np.testing.assert_array_equal(q[y:y+2, x:x+2].mean((0, 1)), p)
            r, valid, info = read_tifxyz(out/"if-rejected.tifxyz")
            self.assertEqual(info["review"], report)
            self.assertEqual(central(r, valid), report["trimmed_faces"])
            self.assertFalse(valid[y, x])
            np.testing.assert_array_equal(r[valid], q[valid])
            self.assertRaises(SystemExit, main, args)
            args[6] = str(root/"first"/"bad")
            self.assertRaises(SystemExit, main, args)

    def test_cli_native_and_no_marker(self):
        with TemporaryDirectory() as temp, redirect_stderr(io.StringIO()), redirect_stdout(io.StringIO()):
            root = Path(temp)
            q, v = grid(3)
            np.savez(root/"grid.npz", accepted_xyz=q, accepted_ok=v)
            write_tifxyz(root/"surface", q, v)
            args = ["check-edge", "--native-grid", str(root/"grid.npz"),
                    "--extra", str(root/"surface"), "--out", str(root/"review")]
            self.assertEqual(main(args), 3)
            self.assertFalse((root/"review"/"inspect.json").exists())
            self.assertTrue((root/"review"/"report.json").exists())


if __name__ == "__main__":
    unittest.main()
