# SPDX-License-Identifier: MIT
"""Synthetic TIFXYZ fixtures. Set VC3D_APPRUN to a trusted local AppRun for the CLI check."""

import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from uuid import UUID

import numpy as np
import tifffile

from scroll_layers.tifxyz import read_tifxyz, write_tifxyz


class TestTifxyz(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.target = self.root / "surface.tifxyz"
        row, col = np.indices((6, 11))
        self.xyz = np.stack((10. + 10 * col, 10. + 20 * row, row * 0. + 64), axis=-1)
        self.ok = np.ones(row.shape, bool)

    def test_roundtrip_anisotropic_header_and_area(self):
        self.ok[2, 4] = False
        self.xyz[2, 4] = [np.nan, -99., np.inf]
        meta = write_tifxyz(self.target, self.xyz, self.ok, voxel_um=8.64,
                            metadata={"source": "synthetic", "ids": (1, 2)})
        xyz, ok, stored = read_tifxyz(self.target)
        self.assertEqual(stored, meta)
        self.assertEqual(stored["type"], "seg")
        self.assertEqual(stored["format"], "tifxyz")
        self.assertEqual(stored["ids"], [1, 2])
        self.assertEqual(stored["source"], "synthetic")
        self.assertEqual(UUID(stored["uuid"]).version, 4)
        self.assertEqual(stored["scale"], [.1, .05])
        self.assertEqual(stored["bbox"], [[10., 10., 64.], [110., 110., 64.]])
        self.assertEqual(stored["area_vx2"], 46 * 200.)
        self.assertAlmostEqual(stored["area_cm2"], 46 * 200. * 8.64**2 / 1e8)
        self.assertEqual(stored["voxel_size_um"], 8.64)
        self.assertEqual(xyz.dtype, np.float32)
        self.assertEqual(ok.dtype, bool)
        np.testing.assert_array_equal(ok, self.ok)
        np.testing.assert_array_equal(xyz[ok], self.xyz[ok])
        np.testing.assert_array_equal(xyz[~ok], -1.)
        self.assertTrue(np.isnan(self.xyz[2, 4, 0]))
        for i, name in enumerate(("x", "y", "z", "mask")):
            path = self.target / f"{name}.tif"
            with tifffile.TiffFile(path) as tif:
                self.assertEqual(tif.byteorder, "<")
                self.assertEqual(len(tif.pages), 1)
                page = tif.pages[0]
                self.assertEqual(page.shape, ok.shape)
                self.assertEqual(page.dtype, np.uint8 if i == 3 else np.float32)
                self.assertEqual(page.compression, 1)
                self.assertEqual(page.photometric, 1)
                self.assertEqual(len(page.dataoffsets), 1)
                self.assertFalse(page.is_tiled)
                self.assertTrue(page.is_memmappable)
                np.testing.assert_array_equal(page.asarray(), ok * 255 if i == 3 else xyz[..., i])

    def test_diagonal_and_native_float32_bbox(self):
        grid = np.array([[[0., 0., 0.], [3., 0., 0.]],
                         [[0., 4., 0.], [3., 4., 2.]]])
        grid[..., 2] += 1.
        meta = write_tifxyz(self.target, grid, self.ok[:2, :2], pitch=(3, 4))
        expected = (3 * np.hypot(4., 2.) + 4 * np.hypot(3., 2.)) / 2
        self.assertAlmostEqual(meta["area_vx2"], expected)
        self.assertEqual(meta["scale"], [1 / 3, 1 / 4])
        self.assertNotIn("area_cm2", meta)
        self.assertNotIn("voxel_size_um", meta)
        grid[0, 0] = [1 / 3, 0., 1.]
        grid[1, 1] = -1
        other = write_tifxyz(self.root / "second mesh", grid, grid[..., 0] >= 0)
        self.assertEqual(other["area_vx2"], 0.)
        self.assertEqual(other["bbox"][1], [3., 4., 1.])
        self.assertNotEqual(meta["uuid"], other["uuid"])

    def test_legacy_holes_no_mask_sparse_edge_and_tiled_input(self):
        self.target.mkdir()
        data = self.xyz.astype("f4")
        data[0, 0] = 0.
        data[0, 1, 2] = -1.
        data[0, 2, 0] = np.nan
        data[0, 3, 1] = np.inf
        data[1:, :] = -1.
        for i, a in enumerate("xyz"):
            tifffile.imwrite(self.target / f"{a}.tif", data[..., i], tile=(16, 16))
        legacy = {"scale": [.05, .05], "uuid": "output_tifxyz", "type": "seg"}
        (self.target / "meta.json").write_text(json.dumps(legacy))
        xyz, keep, meta = read_tifxyz(self.target)
        self.assertEqual(meta, legacy)
        self.assertEqual(keep.sum(), 7)
        self.assertFalse(keep[0, 0])
        np.testing.assert_array_equal(xyz[~keep], -1.)
        d = self.root / "edge"
        result = write_tifxyz(d, xyz[:1], keep[:1])
        self.assertEqual(result["area_vx2"], 0.)
        self.assertEqual(result["bbox"][1][0], 110.)
        np.testing.assert_array_equal(read_tifxyz(d)[1], keep[:1])

    def test_vc3d_zero_z(self):
        for z in (0., 1.e-90):
            self.xyz[0, 0] = [0., 0., z]
            with self.assertRaisesRegex(ValueError, "positive Z"):
                write_tifxyz(self.target, self.xyz, self.ok)
            self.assertFalse(self.target.exists())
        self.xyz[0, 0] = [0., 0., .001]
        write_tifxyz(self.target, self.xyz, self.ok)
        self.assertTrue(read_tifxyz(self.target)[1].all())

    def test_first_mask_page_and_block_veto(self):
        self.ok[0, 0] = False
        write_tifxyz(self.target, self.xyz, self.ok)
        masks = np.full((2, 12, 33), 255, dtype=np.uint8)
        masks[0, 3, 7] = 0
        masks[1] = 0
        tifffile.imwrite(self.target / "mask.tif", masks, photometric="minisblack")
        xyz, valid, _ = read_tifxyz(self.target)
        self.ok[1, 2] = False
        np.testing.assert_array_equal(valid, self.ok)
        np.testing.assert_array_equal(xyz[~valid], -1.)

    def test_malformed_input_and_missing_file(self):
        write_tifxyz(self.target, self.xyz, self.ok)
        tifffile.imwrite(self.target / "mask.tif", np.ones((11, 33), dtype="u1"))
        with self.assertRaisesRegex(ValueError, "Mask dimensions"):
            read_tifxyz(self.target)
        tifffile.imwrite(self.target / "y.tif", self.xyz[:4, :, 1])
        with self.assertRaisesRegex(ValueError, "shapes"):
            read_tifxyz(self.target)
        (self.target / "x.tif").unlink()
        with self.assertRaises(FileNotFoundError):
            read_tifxyz(self.target)
        for doc in ([], {}, {"format": "obj", "scale": [1, 1]}, {"scale": [0, 1]},
                    {"scale": ["1", "1"]}, {"scale": [1, np.inf]}):
            (self.target / "meta.json").write_text(json.dumps(doc))
            with self.assertRaises(ValueError):
                read_tifxyz(self.target)

    def test_preflight_leaves_no_directory_on_invalid_inputs(self):
        bad = self.root / "absent" / "surface"
        bad_options = [dict(pitch=p) for p in ([0., 1.], [1.], None, [-1., 1.], [np.nan, 1.], [1e-50, 1.])]
        bad_options += [dict(voxel_um=x) for x in (0., np.inf, "8", True)]
        bad_options += [dict(metadata={k: 1}) for k in ("uuid", "scale", "area_cm2", "format", "bbox")]
        bad_options += [dict(metadata={"nested": [np.nan]})]
        for kw in bad_options:
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                write_tifxyz(bad, self.xyz, self.ok, **kw)
        for grid, mask in ((self.xyz, self.ok[:-1]), (self.xyz, ~self.ok), (self.xyz, self.ok.astype("u1")),
                           (self.xyz[:, :, :2], self.ok), (self.xyz.astype(complex), self.ok)):
            with self.assertRaises(ValueError):
                write_tifxyz(bad, grid, mask)
        for value in (np.nan, np.inf, -1., 1e100):
            self.xyz[0, 0, 0] = value
            with self.assertRaises(ValueError):
                write_tifxyz(bad, self.xyz, self.ok)
        self.assertEqual(list(self.root.iterdir()), [])

    def test_never_replace_an_existing_directory_or_symlink(self):
        self.target.mkdir()
        with self.assertRaises(FileExistsError):
            write_tifxyz(self.target, self.xyz, self.ok)
        user = self.target / "x.tif"
        user.write_bytes(b"existing mesh")
        with self.assertRaises(FileExistsError):
            write_tifxyz(self.target, self.xyz, self.ok)
        self.assertEqual(user.read_bytes(), b"existing mesh")
        if os.name == "posix":
            link = self.root / "broken"
            link.symlink_to(self.root / "missing")
            with self.assertRaises(FileExistsError):
                write_tifxyz(link, self.xyz, self.ok)
            self.assertTrue(link.is_symlink())

    def test_failure_and_readback_mismatch_cannot_publish(self):
        with patch("scroll_layers.tifxyz.tifffile.imwrite", side_effect=OSError("interrupted")):
            with self.assertRaises(OSError):
                write_tifxyz(self.target, self.xyz, self.ok)
        self.assertEqual(list(self.root.iterdir()), [])
        with patch("scroll_layers.tifxyz.read_tifxyz", return_value=(self.xyz + 1, self.ok, {})):
            with self.assertRaisesRegex(OSError, "verification"):
                write_tifxyz(self.target, self.xyz, self.ok)
        self.assertEqual(list(self.root.iterdir()), [])

    def test_competing_publisher_keeps_its_mesh(self):
        def competing_writer(stage):
            self.assertFalse(self.target.exists())
            self.target.mkdir()
            (self.target / "x.tif").write_bytes(b"other writer")
            return read_tifxyz(stage)

        with patch("scroll_layers.tifxyz.read_tifxyz", side_effect=competing_writer):
            with self.assertRaises(FileExistsError):
                write_tifxyz(self.target, self.xyz, self.ok)
        self.assertEqual((self.target / "x.tif").read_bytes(), b"other writer")
        self.assertEqual(list(self.root.iterdir()), [self.target])

    def test_detects_damaged_sentinel_under_validity_mask(self):
        writer = tifffile.imwrite
        self.ok[1, 2] = False

        def faulty_writer(path, data, **kwargs):
            if path.name == "y.tif":
                data = data.copy()
                data[1, 2] = 123.
            writer(path, data, **kwargs)

        with patch("scroll_layers.tifxyz.tifffile.imwrite", side_effect=faulty_writer):
            with self.assertRaisesRegex(OSError, "y.tif"):
                write_tifxyz(self.target, self.xyz, self.ok)
        self.assertEqual(list(self.root.iterdir()), [])

    @unittest.skipUnless(os.environ.get("VC3D_APPRUN"), "optional local VC3D CLI")
    def test_native_anisotropic_render_and_obj(self):
        runner = str(Path(os.environ["VC3D_APPRUN"]).resolve())
        write_tifxyz(self.target, self.xyz, self.ok, voxel_um=8.64)
        volume = self.root / "synthetic.ome.zarr"
        level = volume / "0"
        level.mkdir(parents=True)
        axes = [dict(name=a, type="space", unit="micrometer") for a in "zyx"]
        dataset = dict(path="0", coordinateTransformations=[dict(type="scale", scale=[8.64] * 3)])
        scale = dict(version="0.4", name=volume.name, axes=axes, datasets=[dataset])
        (volume / ".zgroup").write_text(json.dumps(dict(zarr_format=2)))
        (volume / ".zattrs").write_text(json.dumps(dict(multiscales=[scale])))
        (level / ".zarray").write_text(json.dumps(dict(
            shape=[128] * 3, chunks=[128] * 3, dtype="|u1", fill_value=0, order="C",
            filters=None, dimension_separator=".", compressor=None, zarr_format=2)))
        plane = np.indices((128, 128)).sum(0).astype("u1")
        (level / "0.0.0").write_bytes(np.broadcast_to(plane, (128,) * 3).tobytes())
        env = dict(os.environ, HOME=str(self.root), TMPDIR=str(self.root), CUDA_VISIBLE_DEVICES="",
                   XDG_CONFIG_HOME=str(self.root), XDG_CACHE_HOME=str(self.root),
                   XDG_DATA_HOME=str(self.root), OMP_NUM_THREADS="1")

        def run(*args):
            result = subprocess.run([runner, *args], env=env, cwd=self.root, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
            self.assertEqual(result.returncode, 0, result.stdout)

        folder = self.root / "render"
        run("vc_render_tifxyz", "-v", volume, "-s", self.target, "-g", "0", "--scale", "1",
            "--num-slices", "1", "--slice-step", "1", "--surface-interpolation", "linear",
            "--pyramid", "0", "--voxel-size", "8.64", "--voxel-unit", "micrometer",
            "--cache-gb", "1", "--tif-output", folder)
        pixels = tifffile.imread(next(folder.glob("*.tif*")))
        self.assertEqual(pixels.shape, (120, 110))
        # CT(x,y,z) = x + y. Pixel centers start half a voxel along each axis.
        center = np.s_[25:75, 15:85]
        expected = np.indices(pixels.shape).sum(0) + 21
        np.testing.assert_array_equal(pixels[center], expected[center])
        obj = self.root / "mesh.obj"
        run("vc_tifxyz2obj", self.target, obj, "--no-inpaint")
        lines = obj.read_text().splitlines()
        self.assertEqual(sum(s.startswith("v ") for s in lines), 66)
        self.assertEqual(sum(s.startswith("f ") for s in lines), 100)


if __name__ == "__main__":
    unittest.main()
