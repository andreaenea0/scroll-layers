# SPDX-License-Identifier: MIT
"""Point to reader to registered grid, with an analytic CT and no weights."""

from pathlib import Path
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import tifffile
from scipy import ndimage as ndi

from . import ink_loupe, patch_point


def check():
    class Scan:
        shape = (384, 384, 384)

        def __init__(self, path):
            self.path = path
            self.raw = np.empty(self.shape, "u1")
            z, _, x = np.ogrid[:384, :1, :384]
            self.raw[:] = np.rint(48+160*np.exp(-0.2*(x-233-0.0007*(z-192)**2)**2))

        def _path(self, key):
            return self.path / ".".join(map(str, key))

        def _ensure(self, key):
            region = tuple(slice(128*k, 128*(k+1)) for k in key)
            self.raw[region].tofile(self._path(key))

    def reader(raw):
        return raw[..., 8] / 255.0

    with TemporaryDirectory() as tmp, ThreadPoolExecutor(2) as pool:
        scan = Scan(Path(tmp))
        sample = ink_loupe.Sampler(scan, pool)
        q = np.random.default_rng(42).uniform(122, 268, (500, 3))
        try:
            ink_loupe.Sampler(scan, pool, limit=1)(q)
        except ValueError:
            pass
        else:
            raise AssertionError("Cache limit exceeded")
        np.testing.assert_array_equal(sample(q), ndi.map_coordinates(scan.raw, q.T, order=1, output="f4"))
        point = np.array([192, 192, 233])
        result = ink_loupe.loupe(sample, reader, point, scan.shape, side=128)
        value, raw, small, xyz, info = result
        assert value.shape == (128, 128) and raw.shape == (128, 128, 18)
        assert xyz.shape == (33, 33, 3) and info["local_anisotropy"] > 0.9
        assert np.linalg.norm(point - xyz[16,16,::-1]) < 0.5
        assert np.all(np.diff(xyz[..., 2], axis=0) < 0)
        expected = 0.5*(raw[..., 9]/255.0 + raw[..., 8]/255.0)
        np.testing.assert_allclose(value, expected, atol=1e-6)
        answer, _, _, _ = patch_point.read_point(sample, reader, point, scan.shape, side=128)
        np.testing.assert_array_equal(answer, small)
        folder = Path(tmp) / "sample"
        ink_loupe.write(folder, "20000101000000", result)
        np.testing.assert_array_equal(tifffile.imread(folder/"ink.tif"), value)
        np.testing.assert_array_equal(tifffile.imread(folder/"stack.tif"), np.moveaxis(raw, -1, 0))
        for k, image in zip("xyz", np.moveaxis(xyz, -1, 0)):
            grid = tifffile.imread(folder/"patch.tifxyz"/(k + ".tif"))
            np.testing.assert_array_equal(grid, image.astype("f4"))
    print("CT sampler, orientation, both stacks, sign view and saved coordinates passed")


if __name__ == "__main__":
    check()
