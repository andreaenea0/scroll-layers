"""Synthetic checks. Run: python -m unittest recto.axisfree.test_axisfree"""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np

from recto.axisfree.atlas_field import main as make_tiles
from recto.axisfree.atlas_field import pyramid_scale, tiles
from recto.axisfree.constraints import chains, lines, steps, write_doubtful, write_relative, write_same
from recto.axisfree.field import Field
from recto.axisfree.flatten import clean, flatten, unroll
from recto.axisfree.graph import turning
from recto.axisfree.merge import merge, umbilicus
from recto.axisfree.native import contract
from recto.axisfree.order import windings
from recto.axisfree.run import run
from recto.axisfree.sample import roll
from recto.axisfree.score import describe, match, score
from recto.axisfree.solve import next_sheets
from recto.axisfree.support import distances
from recto.axisfree.tifxyz import area, read, write


def tile(folder, distance, origin=(1000, 500, 700), **more):
    """Field of a stack from the signed distance of every voxel to its closest recto face."""
    path = Path(folder) / "field.npz"
    crest = (255 * np.exp(-((distance / 1.2) ** 2))).astype(np.uint8)
    recto = (np.clip(distance, -5, 5) * 25 + 128).astype(np.uint8)
    np.savez(path, origin_zyx=np.array(origin), crest=crest, s_recto=recto, **more)
    return path


class AxisFree(unittest.TestCase):
    def test_spiral_is_one_sheet(self):
        """Six windings over two slabs come out as one sheet with the right turns, area and flat metric."""
        pitch, shape = 14, (384, 230, 230)
        with tempfile.TemporaryDirectory() as folder:
            field = Field([tile(folder, roll(shape, pitch))])
            sheets = run(field)
            number, share = windings(sheets)
            path = Path(folder) / "relative_windings.json"
            count, points = write_relative(path, sheets, number, field, trusted=0.8)
            saved = json.loads(path.read_text())["collections"]
            outward, trust = steps(sheets, number, field)
            unsure, _ = write_doubtful(path, sheets, number, field, trusted=1.0, least=0.0)
            check = json.loads(path.read_text())["collections"]
            grid = flatten(sheets, 0)[0]
            along = lines(grid, 10.0)
            write_same(path, [("sheet_00000", line) for line in along])
            same = json.loads(path.read_text())["collections"]
        p = sheets.patches
        main = sheets.label == 0
        self.assertGreater(p.size[main].sum() / p.size.sum(), 0.95)
        y, x = p.point[main, 1] - 500 - shape[1] / 2, p.point[main, 2] - 700 - shape[2] / 2
        true = np.round(np.hypot(y, x) / pitch - np.arctan2(y, x) / (2 * np.pi)) + np.arctan2(y, x) / (2 * np.pi)
        found = sheets.turn[main]
        error = min(np.ptp(s * found - true) for s in (-1, 1))
        self.assertLess(error, 0.2)
        inward = -(p.normal[main, 1] * y + p.normal[main, 2] * x) / np.hypot(y, x)
        self.assertGreater(np.quantile(inward, 0.01), 0.8)
        grid, _, facts = flatten(sheets, 0)
        self.assertLess(facts["median_stretch"], 0.02)
        true = np.round(np.hypot(y, x) / pitch - np.arctan2(y, x) % (2 * np.pi) / (2 * np.pi))
        offset = number[main] + true  # the recto side looks to the centre and to -x where the angle is 0
        self.assertGreater((offset == np.median(offset)).mean(), 0.95)
        self.assertGreater(share[0], 0.95)
        self.assertAlmostEqual(area(grid) / p.size[main].sum(), 1, delta=0.15)
        self.assertGreater(trust[outward >= 0].min(), 0)
        outward[trust < 0.8] = -1
        found = chains(sheets, outward)
        self.assertGreater(len(found), 10)
        radius = np.hypot(p.point[:, 1] - 500 - shape[1] / 2, p.point[:, 2] - 700 - shape[2] / 2)
        for chain in found:  # every step goes one pitch away from the centre
            np.testing.assert_allclose(np.diff(radius[chain]), pitch, atol=3)
        self.assertEqual((len(saved), sum(len(c["points"]) for c in saved.values())), (count, points))
        first = [saved["1"]["points"][str(i + 1)] for i in range(len(found[0]))]
        self.assertEqual([q["wind_a"] for q in first], list(range(len(first))))
        np.testing.assert_allclose(first[0]["p"][::-1], p.point[found[0][0]], atol=0.01)
        self.assertEqual(len(saved["1"]["metadata"]["trust"]), len(first) - 1)
        rising = [c["metadata"]["trust"] for c in check.values()]
        self.assertEqual((len(rising), rising), (unsure, sorted(rising)))
        self.assertEqual({len(c["points"]) for c in check.values()}, {2})
        self.assertGreater(max(map(len, along)), 28)  # two turns at the rim are 26 points
        for line in along:  # followed round the centre, a line stays on the one spiral sheet
            y, x = line[:, 1] - 500 - shape[1] / 2, line[:, 2] - 700 - shape[2] / 2
            self.assertLess(np.ptp(np.hypot(y, x) / pitch - np.unwrap(np.arctan2(y, x)) / (2 * np.pi)), 0.5)
        self.assertEqual(len(same), len(along))
        self.assertNotIn("wind_a", str(same))

    def test_tiles_of_unknown_origin_are_refused(self):
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "z00000_y00000_x00000.npz").touch()
            line = ["atlas_field", folder, "--volume", "scan.zarr", "--box", "0", "0", "0", "300", "300", "300"]
            with mock.patch("sys.argv", line), self.assertRaisesRegex(SystemExit, "unknown"):
                make_tiles()
            self.assertFalse((Path(folder) / "source.json").exists())

    def test_a_chain_never_meets_itself(self):
        """Patches 1 to 5 lead round in a ring and 0 leads into it; 6 to 10 are a sound row."""
        point = np.stack([np.zeros(11), np.zeros(11), 200.0 * np.arange(11)], 1)
        sheets = SimpleNamespace(patches=SimpleNamespace(point=point), label=np.arange(11))
        outward = np.array([1, 2, 3, 4, 5, 1, 7, 8, 9, 10, -1])
        self.assertEqual(chains(sheets, outward), [[6, 7, 8, 9, 10]])

    def test_a_long_chain_goes_on(self):
        """It is cut, and its parts share a patch. A rest of two patches is too short."""
        point = np.stack([np.zeros(9), np.zeros(9), 200.0 * np.arange(9)], 1)
        sheets = SimpleNamespace(patches=SimpleNamespace(point=point), label=np.arange(9))
        outward = np.array([1, 2, 3, 4, 5, 6, 7, 8, -1])
        found = chains(sheets, outward, longest=4)
        self.assertEqual(found, [[0, 1, 2, 3], [3, 4, 5, 6], [6, 7, 8]])
        self.assertEqual(chains(sheets, np.r_[outward[:7], -1, -1], longest=4), found[:2])

    def test_touching_sheets_stay_apart(self):
        """Four flat sheets, two of them pressed together to four voxels in the middle."""
        shape = (192, 80, 240)
        x = np.arange(shape[2])
        dip = 10 * np.exp(-(((x - 120) / 30) ** 2))
        height = np.stack([np.full(shape[2], 12.0), 26 + 0 * dip, 40 - dip, 58 - dip])
        y = np.arange(shape[1])[:, None]
        d = y[None] - height[:, None, :]
        closest = np.take_along_axis(d, abs(d).argmin(0)[None], 0)[0]
        with tempfile.TemporaryDirectory() as folder:
            sheets = run(Field([tile(folder, np.broadcast_to(closest, shape))]))
        p = sheets.patches
        px, py = p.point[:, 2] - 700, p.point[:, 1] - 500
        true = abs(py - height[:, np.clip(px.round().astype(int), 0, shape[2] - 1)]).argmin(0)
        for k in range(4):
            size = np.bincount(sheets.label[true == k], p.size[true == k])
            self.assertGreater(size.max() / size.sum(), 0.9)
            self.assertGreater((true[sheets.label == size.argmax()] == k).mean(), 0.98)
        name = [np.bincount(sheets.label[true == k], p.size[true == k]).argmax() for k in range(4)]
        facing = next_sheets(sheets)
        for k in range(3):  # the recto side looks toward larger y
            self.assertEqual(facing[name[k], 1][0][0], name[k + 1])
            self.assertEqual(facing[name[k + 1], 0][0][0], name[k])
        number = windings(sheets)[0]
        self.assertEqual(
            [number[sheets.label == n][0] - number[sheets.label == name[0]][0] for n in name], [0, 1, 2, 3]
        )

    def test_tiles_cover_a_box(self):
        low, high = (5, 1000, 0), (150, 2300, 593)
        seen, found = np.zeros(np.subtract(high, low), np.uint8), list(tiles(low, high))
        for a, b in found:
            self.assertTrue((np.subtract(b, a) >= 144).all() and (np.subtract(b, a) <= 592).all())
            seen[tuple(slice(p - q, r - q) for p, r, q in zip(a, b, low, strict=True))] = 1
        self.assertTrue(seen.all())
        self.assertEqual((len(found), len(set(found))), (6, 6))

    def test_sheets_that_face_each_other_are_no_step(self):
        """Half of a stack faces the other way. No step goes to and fro between the two sheets in the middle."""
        shape = (200, 72, 100)
        distance = (np.arange(shape[1]) % 18) - 9.0
        distance = np.broadcast_to(np.where(np.arange(shape[1]) < 36, -distance, distance)[:, None], shape)
        with tempfile.TemporaryDirectory() as folder:
            field = Field([tile(folder, distance)])
            sheets = run(field)
            number, _ = windings(sheets)
            outward, _ = steps(sheets, number, field)
        normal, behind = sheets.patches.normal, sheets.patches.facing[:, 0]
        met = np.flatnonzero(behind >= 0)
        against = met[np.einsum("ij,ij->i", normal[met], normal[behind[met]]) < 0]
        self.assertGreater(len(against), 100)
        self.assertTrue((outward[against] < 0).all())
        self.assertGreater((outward >= 0).sum(), 100)

    def test_coarser_level_gives_level_zero_positions(self):
        """The same stack as level 0 and as a level 4 times coarser: same windings, positions at the same place."""
        self.assertEqual(pyramid_scale((33592, 15761, 15761), (8398, 3941, 3941)), 4)
        self.assertEqual(pyramid_scale((900, 500, 700), (900, 500, 700)), 1)
        with self.assertRaises(SystemExit):
            pyramid_scale((900, 500, 700), (225, 250, 175))
        shape = (200, 72, 120)  # sheets every 18 voxels, facing down y; every axis has its own size and origin
        distance = np.broadcast_to((np.arange(shape[1])[:, None] % 18) - 9.0, shape)
        found = []
        with tempfile.TemporaryDirectory() as folder:
            for more in ({}, {"scale": 4}):
                field, out = Field([tile(folder, distance, (40, 500, 1300), **more)]), Path(folder) / f"out{len(more)}"
                command = [sys.executable, "-m", "recto.axisfree", str(out), str(field.tiles[0][0])]
                command += ["--microns", "9.4", "--smallest", "0.001", "--trusted", "0.5"]
                subprocess.run(command, check=True, capture_output=True)
                marks = {
                    n: [
                        [(q["p"], q.get("wind_a")) for q in c["points"].values()]
                        for c in json.loads((out / f"{n}.json").read_text())["collections"].values()
                    ]
                    for n in ("relative_windings", "same_winding")
                }
                facts = json.loads((out / "sheets.json").read_text())
                grids = [read(out / f"{s['name']}.tifxyz") for s in facts["sheets"]]
                far = distances(field, field.tile_voxels(np.concatenate([g[np.isfinite(g).all(-1)] for g in grids])))
                found.append((marks, facts["area_cm2"], grids, (far >= 0).mean()))
            mixed = Path(folder) / "mixed"
            mixed.mkdir()
            other = tile(mixed, distance)
            with self.assertRaises(ValueError):
                Field([other, field.tiles[0][0]])
        (fine, area_fine, grid_fine, near_fine), (coarse, area_coarse, grid_coarse, near_coarse) = found
        self.assertAlmostEqual(area_fine, area_coarse)
        self.assertEqual(near_fine, near_coarse)
        self.assertGreater(near_fine, 0.6)  # the rim of 20 voxels past the last patch has no crest
        for a, b in zip(grid_fine, grid_coarse, strict=True):
            np.testing.assert_allclose(b, a * 4, atol=1e-2)
        for n in fine:
            self.assertGreater(len(fine[n]), 1)
            for a, b in zip(fine[n], coarse[n], strict=True):
                self.assertEqual([w for _, w in a], [w for _, w in b])
                at, there = (np.array([p for p, _ in c]) for c in (a, b))
                np.testing.assert_allclose(there / 4, at, atol=0.02)  # what the spiral fit reads back
                self.assertTrue((at > [1278, 498, 18]).all() and (at < [1442, 574, 262]).all())  # x, y, z and rim

    def test_brightness_separates_air(self):
        ct = np.full((8, 8, 8), 40, np.uint8)
        ct[:, 4:] = 100
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "field.npz"
            empty = np.zeros((32, 32, 32), np.uint8)
            np.savez(path, origin_zyx=np.array([10, 20, 30]), crest=empty, s_recto=empty, ct4=ct)
            value, air = Field([path]).brightness(np.array([[12.0, 21, 31], [12, 40, 31]]))
            ct[:, :4] = 90  # papyrus everywhere, a little darker on one side
            np.savez(path, origin_zyx=np.array([10, 20, 30]), crest=empty, s_recto=empty, ct4=ct)
            self.assertIsNone(Field([path]).brightness(np.array([[12.0, 21, 31]])))
        self.assertEqual(value.tolist(), [40, 100])
        self.assertTrue(40 <= air < 100)

    def test_sheets_in_air_are_no_step(self):
        """Eight sheets, the last three in air. No step starts or ends on one of those three."""
        shape = (200, 144, 100)
        distance = np.broadcast_to((np.arange(shape[1])[:, None] % 18) - 9.0, shape)
        ct = np.full([n // 4 for n in shape], 100, np.uint8)
        ct[:, 23:] = 10  # from y = 92 on
        with tempfile.TemporaryDirectory() as folder:
            field = Field([tile(folder, distance, ct4=ct)])
            sheets = run(field)
            outward, _ = steps(sheets, windings(sheets)[0], field)
        y = sheets.patches.point[:, 1] - 500
        a = np.flatnonzero(outward >= 0)
        self.assertGreater(len(a), 100)
        self.assertLess(max(y[a].max(), y[outward[a]].max()), 92)
        self.assertGreater((y > 92).sum(), 100)

    def test_conflict_blocks_drifted_turns(self):
        """A conflict must stop a join even when its turn falls in another bin than the links."""
        u, v, turn = [0, 1, 2, 0], [1, 2, 3, 3], [1.5, -1.5, 0.0, 0.0]
        label, _ = contract(4, u, v, turn, [5.0, 5.0, 5.0, -100.0])
        self.assertNotEqual(label[0], label[3])
        label, at = contract(4, u, v, turn, [5.0, 5.0, 5.0, 1.0])
        self.assertEqual(len(set(label)), 1)
        self.assertAlmostEqual(at[1] - at[0], 1.5, places=4)

    def test_turning_sign(self):
        a = np.deg2rad([0, 30, 60])
        normal = np.c_[np.zeros(3), np.sin(a), np.cos(a)]
        np.testing.assert_allclose(abs(turning(normal, np.array([0, 0]), np.array([1, 2]))), a[1:], atol=1e-9)

    def test_surface_round_trip(self):
        z, y = np.meshgrid(np.arange(5) * 20.0 + 100, np.arange(7) * 20.0 + 300, indexing="ij")
        grid = np.stack([z, y, np.full_like(z, 50)], -1)
        grid[0, 0] = np.nan
        with tempfile.TemporaryDirectory() as folder:
            write(Path(folder) / "a.tifxyz", grid, np.ones(z.shape), 20)
            back = read(Path(folder) / "a.tifxyz")
        np.testing.assert_allclose(back, grid)
        self.assertAlmostEqual(area(back), (4 * 6 - 1) * 400)

    def test_clean_removes_folds_and_crossings(self):
        z, x = np.meshgrid(np.arange(6) * 20.0, np.arange(30) * 20.0, indexing="ij")
        grid = np.stack([z, np.zeros_like(z), x], -1)
        kept, _ = clean(grid, np.ones(z.shape), 20)
        np.testing.assert_array_equal(kept, grid)
        folded = grid.copy()
        folded[2, 5, 2] += 45
        quality = np.ones(z.shape)
        quality[2, 5] = 0.1
        kept, _ = clean(folded, quality, 20)
        self.assertEqual(np.isnan(kept[..., 0]).sum(), 1)
        t = np.arange(48)
        y, x = 76 * np.sin(t * np.pi / 12), 76 * np.cos(t * np.pi / 12) + 3 * t  # loops that cross
        loop = np.stack(np.broadcast_arrays(np.arange(6)[:, None] * 20.0, y, x), -1)
        kept, _ = clean(loop, np.ones(loop.shape[:2]), 20)
        self.assertTrue(np.isnan(kept[..., 0]).any(1).all())

    def test_blocks_are_joined(self):
        """Points keep their order and get numbers of their own, and a chain that runs inward is dropped."""
        away = np.array([[60, 0, 5], [70, 0, 5], [80, 0, 5.0]])
        with tempfile.TemporaryDirectory() as folder:
            blocks = [Path(folder) / name for name in ("a", "b")]
            for block, chain in zip(blocks, (away, away[::-1]), strict=True):
                block.mkdir()
                same = [("sheet_00000", chain[:, ::-1])] * 2
                write_same(block / "same_winding.json", same)
                write_same(block / "relative_windings.json", same[:1])
            path = Path(folder) / "umbilicus.json"
            path.write_text(json.dumps({"control_points": [{"z": 9, "y": 0, "x": 5}, {"z": 0, "y": 0, "x": 5}]}))
            centre = umbilicus(path, 10.0)
            self.assertEqual(centre.tolist(), [[0, 0, 50], [90, 0, 50]])
            points = [{"x": 5, "y": 0, "z": 9}, {"x": 5, "y": 0, "z": 0}]
            path.write_text(json.dumps({"vc_umbilicus_json_version": "1", "points": points}))
            self.assertEqual(umbilicus(path, 10.0).tolist(), centre.tolist())  # as VC3D writes it
            path.write_text("{}")
            with self.assertRaisesRegex(ValueError, "no umbilicus"):
                umbilicus(path)
            lines, _ = merge("same_winding", blocks, centre)
            chains, inward = merge("relative_windings", blocks, centre)
            both, none = merge("relative_windings", blocks)
        lines = list(lines["collections"].values())
        self.assertEqual([c["name"][:7] for c in lines], ["a_line_", "a_line_", "b_line_", "b_line_"])
        self.assertEqual([int(k) for c in lines for k in c["points"]], list(range(1, 13)))
        self.assertEqual([p["p"] for p in lines[2]["points"].values()], away[::-1].tolist())
        self.assertEqual((len(chains["collections"]), inward), (1, 1))
        self.assertEqual((len(both["collections"]), none), (2, 0))

    def test_command_line(self):
        """Two workers, a slab without sheets between two full ones, and a run with nothing to export."""
        shape = (600, 64, 96)
        distance = np.broadcast_to(np.arange(shape[1])[:, None] - 30.0, shape).copy()
        distance[180:400] = -5
        with tempfile.TemporaryDirectory() as folder:
            path, out = tile(folder, distance), Path(folder) / "out"
            command = [sys.executable, "-m", "recto.axisfree", str(out), str(path), "--microns", "9.4"]
            subprocess.run([*command, "--smallest", "0.001", "--workers", "2"], check=True, capture_output=True)
            found = json.loads((out / "sheets.json").read_text())
            self.assertEqual(len(found["sheets"]), 2)
            self.assertAlmostEqual(found["area_cm2"] / (380 * 96 * (9.4e-4) ** 2), 1, delta=0.15)
            command[3] = str(out) + "2"
            subprocess.run([*command, "--smallest", "10"], check=True, capture_output=True)
            self.assertEqual(json.loads((Path(command[3]) / "sheets.json").read_text())["sheets"], [])

    def test_long_strip_keeps_its_length(self):
        """The chart of a strip of 12000 patches is as long as the strip."""
        n = 12000
        point = np.c_[np.tile([0.0, 8], n // 2), np.zeros(n), np.repeat(np.arange(n // 2) * 8.0, 2)]
        i = np.arange(n)
        u, v = np.r_[i[::2], i[:-2]], np.r_[i[1::2], i[2:]]
        chart, _, _ = unroll(point, np.tile([0.0, 1, 0], (n, 1)), u, v, np.full(len(u), 4.0))
        self.assertAlmostEqual(np.ptp(chart, 0).max() / np.ptp(point[:, 2]), 1, places=5)

    def test_score_counts_a_switch(self):
        """A surface that moves to the next winding halfway has half of its matches wrong."""
        winding, piece = np.repeat([1, 2], 50), np.zeros(100, int)
        result = score(np.r_[np.zeros(75), np.full(25, 3.0)], piece, np.zeros(100), winding)
        self.assertEqual([result[k] for k in ("within2", "within4", "right", "wrong")], [0.75, 1, 0.5, 0.5])
        self.assertEqual([result[k] for k in ("largest", "joined")], [0.5, 0.5])
        result = score(np.zeros(100), np.repeat([0, 1], 50), np.zeros(100), winding)
        self.assertEqual([result[k] for k in ("right", "wrong", "largest", "joined")], [1, 0, 1, 1])
        halves = score(np.zeros(100), np.repeat([0, 1, 2, 3], 25), np.zeros(100), winding)
        self.assertEqual([halves[k] for k in ("right", "largest", "joined")], [1, 0.5, 0.5])

    def test_score_follows_the_turns(self):
        """One surface over two and a half turns of a spiral is right on every winding, however it is cut in files."""
        t = np.linspace(0, 5 * np.pi, 400)
        r = 60 + 5 * t
        z = np.arange(5) * 6.0
        grid = np.stack(np.broadcast_arrays(z[:, None], r * np.sin(t), r * np.cos(t)), -1) + 500
        winding = np.broadcast_to(np.floor(t / (2 * np.pi)), grid.shape[:2]).ravel()
        reference = np.c_[grid[..., ::-1].reshape(-1, 3), winding]
        reference[:, 2] += 1
        normal, gap = describe(reference)
        self.assertAlmostEqual(np.median(gap), 10 * np.pi, delta=1)
        cut = grid.copy()
        cut[:, 200] = np.nan
        for face in (grid, grid[::-1], cut):  # facing inward, facing outward, in two pieces
            with tempfile.TemporaryDirectory() as folder:
                write(Path(folder) / "a.tifxyz", face, np.ones(face.shape[:2]), 6)
                found = match(folder, reference, normal)
            scores = [score(*found, winding, spiral)["wrong"] for spiral in (-1, 0, 1)]
            self.assertLess(min(scores), 0.02)
            self.assertGreater(scores[1], 0.25)

    def test_support_measures_the_crest(self):
        """Points beside a flat crest get their distance to it, also across a slab border; farther ones get -1."""
        away = np.broadcast_to(np.arange(40, dtype=np.float32)[None, :, None] - 20, (230, 40, 40))
        with tempfile.TemporaryDirectory() as folder:
            z = np.array([1010, 1191, 1192, 1200, 1200])
            points = np.c_[z, 520 + np.array([0, 3, -4, 7, 1]), np.full(5, 720)]
            found = distances(Field([tile(folder, away)]), points)
        self.assertEqual(found.tolist(), [0, 2, 3, -1, 0])


if __name__ == "__main__":
    unittest.main()
