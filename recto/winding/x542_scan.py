"""Sample the open January and April PHerc. 139 acquisitions in one local frame."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from recto.stack.blocks import Grid
from recto.winding.data import source_file

JANUARY = "PHerc0139/volumes/20260102150214-2.399um-0.2m-78keV-masked.zarr/"
APRIL = "PHerc0139/volumes/20260413113053-1.129um-0.2m-59keV-masked.zarr/"
AXIS = "PHerc0139/representations/umbilicus/20260102150214-umbilicus-20260826112529.json"
INFO = {
    APRIL + "transform.json": "f8a6fb72fcd7b41fb0642212c1750bd331c701af1607556e69f9cf632599cbd8",
    AXIS: "8123543f1792ab307a6f6d426469710899aaa0d36a2dc3bc8160ddf7a57a7edb",
}
# Add this ZTR offset in micrometers before sampling the January CT.
OFFSET = np.array([-2.8614745661616325, 3.0823721177875996, 5.610458925366402])
DIGESTS = {
    "a": "37b38c67692026bcd7f5b343d3d22389a1d6a0e91c0486124ad23049f126cc24",
    "b": "f6a6f28aa3738b12f9476338c3ccc7b87eba51209a9eaf375babd1573946dab7",
}


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()


def axes():
    return (np.arange(-800, 801, 2.5), np.arange(-2600, 501, 2.5), np.arange(9150, 10651, 2.5))


def analysis_axes():
    z, t, r = axes()
    return z[20:-20:2], t[4:-40:2], r[8:-8]


class Cached(Grid):
    def _file(self, key, limit):
        p = self.root / key
        if not p.is_file():
            raise FileNotFoundError(p)
        if p.stat().st_size > limit:
            raise ValueError(p)
        return p.read_bytes()


class Frame:
    """Fixed local Cartesian frame of the X542 radial cut, with a pivot at z = 18432."""

    def __init__(self, cache, online):
        def read(k):
            raw = source_file(k, Path(cache), online).read_bytes()
            if hashlib.sha256(raw).hexdigest() != INFO[k]:
                raise ValueError("Check registration data revision")
            return json.loads(raw)

        pts = read(AXIS)["control_points"]
        curve = np.array(sorted((p["z"], p["x"], p["y"]) for p in pts))
        self.ux, self.uy = [np.interp(18432.0, curve[:, 0], curve[:, j]) for j in (1, 2)]
        T = np.eye(4)
        T[:3] = read(APRIL + "transform.json")["transformation_matrix"]
        self.inverse = np.linalg.inv(T)
        theta = np.deg2rad(346.16828742996364)
        self.x, self.y = np.cos(theta), np.sin(theta)

    def january(self, z, t, r):
        z, t, r = np.broadcast_arrays(z, t, r)
        x, y = self.x, self.y
        return np.stack(
            (
                self.ux + (x * r - y * t) / 2.399,
                self.uy + (y * r + x * t) / 2.399,
                18432.0 + z / 2.399,
            ),
            axis=-1,
        )

    def april(self, z, t, r):
        p = self.january(z, t, r)
        return p @ self.inverse[:3, :3].T + self.inverse[:3, 3]

    def project(self, xyz):
        # January XYZ voxels to the same fixed micrometer axes
        x, y = self.x, self.y
        delta = (xyz - self.january(0.0, 0.0, 0.0)) * 2.399
        return delta @ np.array([[0.0, -y, x], [0.0, x, y], [1.0, 0.0, 0.0]])


def sample(grid, transform, level):
    """Trilinear sampling in bounded slabs. Refuse missing CT blocks."""
    z, t, r = axes()
    out = np.empty((len(z), len(t), len(r)), np.uint8)

    def voxel(z, t, r):
        return (transform(z, t, r) + 0.5) / 2**level - 0.5

    for start in range(0, len(z), 80):
        za = z[start : start + 80]
        corners = voxel(za[[0, -1], None, None], t[None, [0, -1], None], r[None, None, [0, -1]])
        lo = (np.floor(corners.min((0, 1, 2))).astype(int) - 3)[::-1]
        hi = (np.ceil(corners.max((0, 1, 2))).astype(int) + 4)[::-1]
        data = grid.cube(lo, hi)
        for i, h in enumerate(za):
            p = voxel(h, t[:, None], r[None, :])
            out[start + i] = ndi.map_coordinates(
                data, (p[:, :, ::-1] - lo).transpose(2, 0, 1), order=1, output=np.uint8
            )
    return out


def raw(cache, online, frame):
    api = Grid if online else Cached
    a = api(APRIL + "1", cache, workers=4)
    b = api(JANUARY + "0", cache, workers=4)
    first = sample(a, frame.april, 1)
    second = sample(b, frame.january, 0)
    return first, second, {"april": len(a.touched), "january": len(b.touched)}


def align(first, second, offset=OFFSET):
    a = first[20:-20:2, 4:-40:2, 8:-8]
    b = ndi.affine_transform(
        second,
        np.diag([2.0, 2.0, 1.0]),
        offset=[20, 4, 8] + offset / 2.5,
        output_shape=a.shape,
        order=1,
        output=np.uint8,
    )
    return np.ascontiguousarray(a), b


def paired(cache, online, frame):
    a, b, info = raw(cache, online, frame)
    x, y = align(a, b)
    info["digests"] = {"a": digest(x), "b": digest(y)}
    if info["digests"] != DIGESTS:
        raise ValueError(
            "Unexpected CT samples. Check source or interpolation version: " + str(info["digests"])
        )
    return x, y, info
