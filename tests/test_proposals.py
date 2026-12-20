"""Cross-check the chooser against the independent geometry metric."""

from contextlib import redirect_stdout, redirect_stderr
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from bench.metric import _valid_faces
from scroll_layers.proposals import central, choose, select, entry_width
from scroll_layers.cli import main
from scroll_layers.tifxyz import write_tifxyz, read_tifxyz


def grid(n=13):
    y, x = np.indices((n, 37))
    points = np.stack((10.*x+50., np.full_like(x, 100.), 20.*y+40.), axis=-1)
    return points, np.ones(points.shape[:2], dtype=bool)


class ProposalTests(unittest.TestCase):
    def test_patch_choice(self):
        full, early, short = grid(), grid(3), grid(7)
        self.assertEqual(select(early, full), (1, (0, 168)))
        self.assertEqual(select(short, full, policy="rescue"), (0, (56, 168)))
        self.assertEqual(select(full, full), (0, (168, 168)))
        self.assertEqual(select(short, full), (1, (56, 168)))
        self.assertEqual(select(grid(1), early), (0, (0, 0)))
        self.assertTrue(choose(0, 1, "rescue"))

    def test_minimum_width(self):
        full, early = grid(), grid(3)
        self.assertEqual(entry_width(*full), 36)
        self.assertEqual(entry_width(*early), 0)
        x, m = grid()
        m[2, 7::7] = False
        self.assertEqual(entry_width(x, m), 6)
        self.assertEqual(select((x, m), early, min_width=6)[0], 0)
        self.assertIsNone(select((x, m), early, min_width=7)[0])
        self.assertEqual(select((x, m), grid(7), min_width=7)[0], 1)
        self.assertEqual(select((x, m), grid(7), min_width=7, policy="rescue")[0], 1)
        x[2, 2, 2] += 100
        self.assertEqual(entry_width(x, m), 5)
        for width in (-1, 37, True, 1.5):
            with self.assertRaises(ValueError):
                select(full, full, min_width=width)

    def test_veto_writes_nothing(self):
        with TemporaryDirectory() as d:
            root = Path(d)
            a, b, out = [root/k for k in ("a", "b", "out")]
            for f in (a, b):
                write_tifxyz(f, *grid(4), pitch=(10., 20.), voxel_um=8.64)
            with redirect_stdout(io.StringIO()):
                code = main(["choose", "--first", str(a), "--extra", str(b),
                             "--min-width", "6", "--out", str(out)])
            self.assertEqual(code, 3)
            self.assertFalse(out.exists())

    def test_bad_inputs(self):
        for pair in [(True, 1), (-1, 0), (1, 169)]:
            with self.assertRaises(ValueError):
                choose(*pair, policy="longer")
        a, b = grid()
        with self.assertRaises(ValueError):
            select((a, b), (a+1., b))
        a[1, 1, 0] = np.inf
        with self.assertRaises(ValueError):
            central(a, b)
        b[1, 1] = False
        self.assertEqual(central(a, b), 168)
        b[0, 1] = False
        with self.assertRaises(ValueError):
            central(a, b)

    def test_count_convention(self):
        rng = np.random.default_rng(5153)
        for n in range(1, 14):
            for _ in range(10):
                a, b = grid(n)
                b[1:] = rng.random(b[1:].shape) > .12
                a[1:] += rng.normal(0., 8., a[1:].shape)
                a[~b] = -1.
                y, x = np.nonzero(_valid_faces(a, 20, b))
                depth, arc = (y+.5)*20., (x+.5)*10.
                expected = ((depth >= 80) & (depth <= 200) & (arc >= 40) & (arc <= 320)).sum()
                self.assertEqual(central(a, b), expected)

    def test_file_round_trip(self):
        with TemporaryDirectory() as d:
            root = Path(d)
            first, extra, out = (root/f"{key}.tifxyz" for key in ["one", "two", "chosen"])
            x, valid = grid()
            write_tifxyz(first, *grid(6), pitch=(10., 20.), voxel_um=8.64)
            write_tifxyz(extra, x, valid, pitch=(10., 20.), voxel_um=8.64)
            command = ["choose", "--extra", str(extra), "--out", str(out)]
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                self.assertEqual(main(command+["--first", str(first)]), 0)
                data, mask, m = read_tifxyz(out)
                self.assertEqual(m["choice"]["selected"], "extra")
                self.assertEqual(m["voxel_size_um"], 8.64)
                np.testing.assert_array_equal(x, data)
                np.testing.assert_array_equal(mask, valid)
                with self.assertRaises(SystemExit):
                    main(command+["--first", str(first)])
                native = root/"grid.npz"
                p, good = grid(6)
                np.savez(native, accepted_xyz=p, accepted_ok=good)
                target = root/"native.tifxyz"
                self.assertEqual(main(["choose", "--native-grid", str(native), "--extra", str(extra),
                                       "--policy", "rescue", "--out", str(target)]), 0)
                self.assertEqual(read_tifxyz(target)[2]["choice"]["selected"], "first")

    def test_inconsistent_calibration(self):
        with TemporaryDirectory() as d:
            a, b, out = (Path(d)/k for k in ("a", "b", "out"))
            write_tifxyz(a, *grid(), pitch=(10., 20.), voxel_um=7.91)
            write_tifxyz(b, *grid(), pitch=(10., 20.), voxel_um=8.64)
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                main(["choose", "--first", str(a), "--extra", str(b), "--out", str(out)])
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
