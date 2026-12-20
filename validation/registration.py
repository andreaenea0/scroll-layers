"""Small geometric checks. These diagnostics never shift the source labels."""

import json
import zlib

import numpy as np
from scipy.ndimage import map_coordinates

from .common import PARIS, cached, encode
from .sources import CUBES, HASHES, MASKS, SCANS, native_urls, reconstruct


def paris_check(seg, path, fetch):
    from numcodecs import Blosc, blosc
    blosc.set_nthreads(1)
    name = "paris-14-16-31.blosc"
    raw = cached(path / name, PARIS + "/0/14/16/31", HASHES[name], 900000, fetch)
    ct = np.frombuffer(Blosc().decode(raw), np.uint8).reshape((128,)*3)
    url = MASKS + CUBES[0] + "/" + CUBES[0] + "_volume.nrrd"
    name = "paris-ct-prefix.bin"
    prefix = cached(path / name, url, HASHES[name], 900001, fetch, byte_range=True)
    raw = zlib.decompressobj(31).decompress(prefix.split(b"\n\n", 1)[1])
    arr = np.frombuffer(raw, np.uint8, count=15*256*256).reshape(15, 256, 256)
    overlap = ct[:, :, 80:95].ravel()

    def corr(t):
        return float(np.corrcoef(overlap, t[48:176, 48:176, :].ravel())[0, 1])

    same = corr(arr.transpose(2, 1, 0))
    flipped = corr(arr.transpose(1, 2, 0))
    if same < .9 or abs(flipped) >= .5:
        raise ValueError("Unexpected NRRD/CT alignment")
    left, right = seg[:, :, 255], seg[:, :, 256]
    both = (left > 0) & (right > 0)
    return dict(compared_voxels=overlap.size, corr=same, swap_yz_corr=flipped,
                seam_support=int(both.sum()), seam_same=int((both & (left == right)).sum()))


def native_check(scroll, grid, path, fetch):
    g = grid.transpose(1, 0, 2)
    idx = np.floor(g[70, 110, ::-1] / 128).astype(int)
    url = native_urls(scroll)[1] + "/0/" + "/".join(map(str, idx))
    name = scroll + "-ct.bin"
    raw = cached(path / name, url, HASHES[name], 128**3, fetch)
    volume = np.frombuffer(raw, np.uint8).reshape((128,)*3)
    dr, dc = np.gradient(g.astype(float), axis=(0, 1))
    n = np.cross(dr, dc)
    n /= np.maximum(np.linalg.norm(n, axis=2, keepdims=True), 1e-12)
    zyx = g[..., ::-1] - 128 * idx
    valid = np.all((zyx >= 10) & (zyx < 117), axis=-1)
    offsets = [-8, -4, 0, 4, 8]
    profile = []
    for d in offsets:
        p = zyx[valid] + n[valid, ::-1] * d
        profile.append(float(map_coordinates(volume, p.T, order=1, output=float).mean()))
    if not valid.any() or not np.isfinite(profile).all() or not volume.max():
        raise ValueError("Empty native CT check")
    return dict(visible_sites=int(valid.sum()), offsets=offsets, mean_intensity=profile)


def check(study, root, fetch):
    sites, ref = reconstruct(study, root, fetch)
    path = root / "sources"
    if study == "paris":
        result = paris_check(ref, path, fetch)
    else:
        first = {s: next(k for k, v in sites.items() if v["scroll"] == s) for s in SCANS}
        result = {s: native_check(s, ref[first[s]], path, fetch) for s in SCANS}
    (root / "registration.json").write_bytes(encode(result))
    print(json.dumps(result, indent=2))
