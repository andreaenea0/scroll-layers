# SPDX-License-Identifier: MIT
"""Tiny flat scan and TIFXYZ with an absent knot and odd chunk edges."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import tifffile
import zarr
from .render_compat import Source
from .render_surface import array, render


def check():
    with TemporaryDirectory() as work:
        root = Path(work)
        vol = root / "vol"
        array(vol, [128] * 3, [128] * 3)
        path = vol / "0/0/0"
        path.parent.mkdir(parents=True)
        a = np.broadcast_to(np.arange(128, dtype="u1")[:, None, None], (128,) * 3)
        path.write_bytes(a.tobytes())
        src = Source(vol)
        seg = root / "xyz"
        seg.mkdir()
        (seg / "meta.json").write_text(json.dumps({"scale": [0.125, 0.125]}))
        y, x = np.indices((12, 12), dtype="f")
        for k, t in zip("xyz", [12 + 8 * x, 8 + 8 * y, np.full_like(x, 56)]):
            t[5, 5] = -1
            tifffile.imwrite(seg / (k + ".tif"), t)
        d = root / "mesh.zarr"
        info = render(src, seg, d, 9.362, depth=4)
        g = zarr.open_group(d, mode="r")
        mask = g["support"][:].astype(bool)
        b = g["0"][:]
        assert (
            mask.shape == (96, 96) and b.shape == (4, 96, 96) and mask.sum() == info["supported_pixels"]
        )
        assert mask[16, 16] and not mask[40, 40] and not mask[0].any()
        assert not np.any(b[:, ~mask]) and np.all(b[:, mask] == np.array([57, 56, 55, 54])[:, None])
        d2 = root / "part.zarr"
        try:
            render(src, seg, d2, 9.362, strict=True)
        except ValueError:
            pass
        else:
            raise AssertionError("Expected incomplete mesh")
        assert not d2.exists()
        render(src, seg, d2, 9.362, crop=[13, 12, 10, 9], depth=3, flip=False, strict=True)
        q = zarr.open_group(d2, mode="r")
        assert q["support"][:].all() and np.all(q["0"][:] == np.array([55, 56, 57])[:, None, None])
        assert q.attrs["crop_xywh"] == [13, 12, 10, 9]
        try:
            render(src, seg, d, 9.362)
        except FileExistsError:
            pass
        else:
            raise AssertionError("Overwrote output")
        path.unlink()
        try:
            render(src, seg, root / "bad.zarr", 9.362)
        except FileNotFoundError:
            pass
        else:
            raise AssertionError("Missing native CT")
        assert not (root / "bad.zarr").exists()
        print("Mask, slice order, boundary, crop, no overwrite and missing CT passed")


if __name__ == "__main__":
    check()
