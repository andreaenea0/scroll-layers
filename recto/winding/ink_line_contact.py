# SPDX-License-Identifier: MIT
"""Distance of tested sites on w088 to published w087 and w089 triangles."""
import argparse
import hashlib
import json
from pathlib import Path

import cv2
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from . import ink_line172 as line

WINDINGS = {
    "087": "20251112000002-w087_20251112000002214_flatboi",
    "089": "20251203230500-w089_20251203230500465_flatboi",
}
DIGESTS = {
    "087-0-z.tif": "dac7e2ea3d6ca6d57d98af7e10d93f35af5d48d90fea5ff5a32145d7330da085",
    "087-0-y.tif": "1fed8851f0dfd241a5f12113c3ec71ee4ff0b8107d195f1fe7bc2cc0100d63d3",
    "087-0-x.tif": "a8aece7b97e8c1b2e2a2cf8b9be034d7a5428b07ff0fae394e9c56ab58820b7f",
    "087-1-z.tif": "61b6acd7a9c42e121a04440b55be7baaed0a2a4e0bc2e1e635566b518f220e36",
    "087-1-y.tif": "ba2972efff0cbf53156fe0c63173e95d9c3de5d94bf8693c1abc051a1157e510",
    "087-1-x.tif": "c1c7d2c4e4bfcf317b03296fc9eb9c332b09b181e3efe4915aad837d864ff255",
    "089-0-z.tif": "65d7af4fae79e2de7ee11b007b46211c222a2cf2b1e5224227e3aff0a6b14132",
    "089-0-y.tif": "54dd109bd1f2eabff6498d3f755639f5d78fffd4d859f2b238d39b88bf4632ac",
    "089-0-x.tif": "fe22c18d9cfbe583d8531e2f2a93e9c41c3ba21158e624e38df478cfe695e0d1",
    "089-1-z.tif": "d3af2f026d3a4507da1bd90d0d2cd248f5b7999d2ad8668ee9c8b234f7424411",
    "089-1-y.tif": "0252151256d8ff46a3ce3af1ac096a63958a425a432d018259c9c0e99d56140a",
    "089-1-x.tif": "c14b1cc2beca91b04c500b3bc9e15744f0ae34287b0dbe6e0fe804ca9dd9a673",
}


def adjacent(root, name, scan, fetch):
    arrays = []
    step = ("20241024131838", "20261206143101")[scan]
    seg = WINDINGS[name]
    base = line.BUCKET + f"PHerc0172/segments/{seg}/mesh/{seg[:14]}-on-{step}-7.91um.tifxyz/"
    for c in "zyx":
        path = root / "neighbors" / f"{name}-{scan}-{c}.tif"
        if path.is_file():
            data = path.read_bytes()
        elif fetch:
            data = line.read_url(base + c + ".tif", 8000000)
        else:
            raise FileNotFoundError(path)
        if hashlib.sha256(data).hexdigest() != DIGESTS[path.name]:
            raise ValueError(f"Check mesh {path}")
        if not path.is_file():
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as f:
                f.write(data)
        arrays.append(cv2.imdecode(np.frombuffer(data, "u1"), -1))
    return np.stack(arrays, -1).astype(float)


def triangles(g):
    valid = np.isfinite(g).all(-1) & (g > 0).all(-1)
    ok = valid[1:, 1:] & valid[1:, :-1] & valid[:-1, 1:] & valid[:-1, :-1]
    a, b = g[:-1, :-1][ok], g[:-1, 1:][ok]
    c, d = g[1:, 1:][ok], g[1:, :-1][ok]
    return np.concatenate([np.stack([a, b, c], 1), np.stack([a, d, c], 1)])


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def distance2(p, v):
    """Minimum squared distance to a triangle, including its boundary."""
    a, b, c = np.moveaxis(v, 1, 0)
    normal = np.cross(b-a, c-a)
    area2 = dot(normal, normal)
    inside = area2 > 1e-14
    best = np.full(len(p), np.inf)
    for start, end in ((a, b), (b, c), (c, a)):
        u, y = end-start, p-start
        inside &= dot(y, np.cross(normal, u)) >= 0
        t = np.clip(dot(u, y) / np.maximum(dot(u, u), 1e-20), 0, 1)
        diff = y - u*t[:, None]
        np.minimum(best, dot(diff, diff), out=best)
    plane = dot(normal, p-a)**2 / np.maximum(area2, 1e-14)
    return np.where(inside, plane, best)


def proximity(p, v):
    """Return contact within 4 or 8 voxels and local neighboring mesh support.

    Every triangle that could be within 8 lies in its own bounding sphere
    inflated by 8. The distance beyond 8 is not needed. A center within 48
    proves there is a measured triangle nearby, even through a mesh gap.
    """
    center = v.mean(1)
    radius = np.linalg.norm(v-center[:, None], axis=2).max(1)
    tree = cKDTree(p)
    nearest = tree.query(center, distance_upper_bound=48.000001)[0]
    nearby = np.flatnonzero(nearest < 48.000001)
    if radius.max() + 8.000001 > 48:
        raise ValueError("Check triangle size")
    # Mark coverage and its distance class separately.
    support = np.zeros(len(p), bool)
    best = np.full(len(p), np.inf)
    for start in range(0, len(nearby), 128):
        k = nearby[start:start+128]
        groups = tree.query_ball_point(center[k], 48, return_sorted=False)
        support[np.concatenate(groups).astype(int)] = True
        k = k[nearest[k] <= 8.000001 + radius[k]]
        if not len(k):
            continue
        groups = tree.query_ball_point(center[k], radius[k]+8.000001, return_sorted=False)
        index = np.concatenate(groups).astype(int)
        k = np.repeat(k, [len(g) for g in groups])
        d = distance2(p[index], v[k])
        np.minimum.at(best, index, d)
    # 0 unknown, 1 distance <=4, 2 distance in (4,8], 3 farther with local support.
    return np.select([best <= 16, best <= 64, support], [1, 2, 3], 0).astype("u1")


def classify(root, scan, fetch):
    p, _, valid = line.strip(line.mesh(root, scan, fetch))
    classes = []
    for name in WINDINGS:
        v = triangles(adjacent(root, name, scan, fetch))
        classes.append(proximity(p, v))
    a, b = classes
    m = np.zeros_like(valid, dtype="u1")
    m[valid] = np.select([(a == 1) | (b == 1), (a == 2) | (b == 2),
                          (a == 3) & (b == 3)], [1, 2, 3], 0)
    return m, valid


def regions(m, valid):
    clear = m == 3
    return dict(near4=m == 1, near8=m == 2, apart=clear,
                inside=clear & (ndi.distance_transform_edt(clear) > 12),
                unknown=(m == 0) & valid)


def evaluate(root, scan, m, valid, fetch, face=False):
    """Reuse the full-support filtered maps from the primary comparison."""
    masks = regions(m, valid)
    refs = {}
    for j, k in enumerate(("july", "november")):
        refs[k] = line.bandpass(line.reference(root, scan, j, fetch), valid)
    tag = "face-v3" if face else "v3"
    with np.load(root / f"w088-{tag}-{scan}.npz") as f:
        if not np.array_equal(f["valid"], valid):
            raise ValueError("Check primary prediction support")
        maps = {k: line.bandpass(f[k], valid) for k in ("mean3", "max2")}
    out = {}
    for name, mask in masks.items():
        region = dict(n=int(mask.sum()))
        for k, x in maps.items():
            region[k] = {
                j: {key: line.corr(x[t][mask], y[t][mask])
                    for t, key in enumerate(("raw", "smooth4", "local4_40"))}
                for j, y in refs.items()
            }
        out[name] = region
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--scan", type=int, choices=[0, 1], required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--geometry-only", action="store_true")
    parser.add_argument("--face", action="store_true")
    a = parser.parse_args()
    cv2.setNumThreads(1)
    m, valid = classify(a.root, a.scan, a.fetch)
    if a.geometry_only:
        print(json.dumps({k: int(x.sum()) for k, x in regions(m, valid).items()}))
    else:
        d = evaluate(a.root, a.scan, m, valid, a.fetch, a.face)
        print(json.dumps(d, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
