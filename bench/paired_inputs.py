"""Prepare native shells and blind punctures from an overlap-rich public cohort."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from scroll_layers.tifxyz import read_tifxyz
from scroll_layers.volume import _HOST, _request, _write
from .overlap_trial import ROOT, digest, encode


MANIFEST = "d9d823d5e21493af0be03b21340046dd9cadcba300824382da18021ba7e38a56"
VOLUMES = {"PHerc0009B": "20250521125136", "PHerc0500P2": "20250820143440",
           "PHerc0814": "20250804134230"}
# The two pilot charts used to check I/O. Exclude the full pilot squares.
PILOTS = {"20250611153340": (141, 56), "20250925204843": (139, 479)}
RADII = (9, 6, 6, 3, 9, 6, 6, 3)
PAD = 8


def manifest():
    data = (ROOT/"bench/paired-inputs.json").read_bytes()
    if sha256(data).hexdigest() != MANIFEST:
        raise ValueError("Check pinned public paths and digests")
    return json.loads(data)


def inputs(cache, fetch=False):
    """Load only the four files of each 20-voxel TIFXYZ. No alternate variant."""
    meshes = {}
    payload = manifest()
    for key, spec in sorted(payload["meshes"].items()):
        path = cache/spec["path"]
        if set(spec["sizes"]) != {"x.tif", "y.tif", "z.tif", "meta.json"}:
            raise ValueError("Unexpected surface files")
        mask = path/"mask.tif"
        if mask.exists() or mask.is_symlink():
            raise ValueError("These source surfaces use coordinate sentinels only")
        for name, n in spec["sizes"].items():
            f = path/name
            if not f.is_file() and not fetch:
                raise FileNotFoundError(f)
            if not 0 < n <= 4_000_000 or (f.exists() and f.stat().st_size != n):
                raise ValueError(f"Check file length for {key}")
            data = f.read_bytes() if f.exists() else _request(f"https://{_HOST}/"+spec["path"]+name, n)
            if len(data) != n or sha256(data).hexdigest() != spec["digests"][name]:
                raise ValueError(f"Unexpected public surface for {key}")
            if not f.exists():
                _write(f, data)
        p, valid, info = read_tifxyz(path)
        if (list(valid.shape) != spec["shape"] or int(valid.sum()) != spec["known"] or
                not np.allclose(info["scale"], .05, rtol=0., atol=1.e-7)):
            raise ValueError("Unexpected surface layout")
        meshes[key] = p
    if len(meshes) != 35 or len(payload["pairs"]) != 30:
        raise ValueError("Missing surface")
    return meshes, payload["pairs"]


def _window(x, y, d):
    return np.s_[x-d:x+d+1, y-d:y+d+1]


def _smooth(p):
    """Exclude torn or folded reference charts in the evaluation window."""
    a, b, c, d = (p[:-1, :-1], p[1:, :-1], p[:-1, 1:], p[1:, 1:])
    u, v = b-a, c-a
    w, z = d-c, d-b
    for edge in (u, v, w, z):
        span = np.linalg.norm(edge, axis=-1)
        if (span < 4.).any() or (span > 38.).any():
            return False
    normal = np.cross(u+w, v+z)
    for x, y in ((u, v), (u, z), (w, v), (w, z)):
        if (np.einsum("...i,...i->...", np.cross(x, y), normal) <= 0.).any():
            return False
    return True


def choose(meshes, pairs):
    """Use only the original chart, its known mask and the pair manifest."""
    records = {}
    for scan, first, second in pairs:
        if scan == "PHerc0009B":
            # No corresponding public m7-L0 prediction on this acquisition.
            continue
        key = scan+"/"+first
        p = meshes[key]
        active = (p >= 0.).all(-1)
        reserved = np.zeros_like(active)
        sid = first[:14]
        if sid in PILOTS:
            reserved[_window(*PILOTS[sid], 15)] = True
        margin = ndi.distance_transform_cdt(np.pad(active, 1), metric="chessboard")[1:-1, 1:-1]
        for j, r in enumerate(RADII, 1):
            d = r+PAD
            forbidden = ndi.maximum_filter(reserved, 2*d+1, mode="constant")
            sites = np.argwhere((margin > d) & ~forbidden)
            if not len(sites):
                continue
            index = sha256(f"paired-pitch20-v1/{key}/{j}".encode()).digest()[:8]
            first_index = int.from_bytes(index, "little") % len(sites)
            for x, y in np.roll(sites, -first_index, axis=0):
                i, k = int(x), int(y)
                if _smooth(p[_window(i, k, r+2)].astype(float)):
                    reserved[_window(i, k, d)] = True
                    name = f"{scan}-{sid}-{j}"
                    if name in records:
                        raise ValueError("Repeated center")
                    records[name] = dict(scan=scan, source=key, donor=scan+"/"+second,
                                         center=[i, k], radius=r)
                    break
    return records


def hole(site):
    r = site["radius"]
    d = r+PAD
    a = np.arange(-d, d+1, dtype=int)
    return _window(*site["center"], d), a[:, None]**2+a[None, :]**2 <= r*r


def hide(meshes, records):
    """Remove every selected position in every role before any prediction."""
    blank = {k: v.copy() for k, v in meshes.items()}
    for site in records.values():
        sl, missing = hole(site)
        view = blank[site["source"]][sl]
        if not (view >= 0.).all():
            raise ValueError("Incomplete or overlapping windows")
        view[missing] = -1.
    return blank


def prepare(cache, out, fetch=False):
    meshes, pairs = inputs(cache, fetch)
    records = choose(meshes, pairs)
    blank = hide(meshes, records)
    out.mkdir(parents=True)
    (out/"blind").mkdir()
    used = sorted({s[t] for s in records.values() for t in ("source", "donor")})
    files = {}
    for i, key in enumerate(used):
        name = f"{i:02d}.npy"
        np.save(out/"blind"/name, blank[key], allow_pickle=False)
        files[key] = dict(name=name, digest=digest(blank[key]))
    doc = dict(records=records, manifest=MANIFEST, files=files)
    (out/"sites.json").write_bytes(encode(doc))
    print(len(records), "gaps, selection SHA-256", sha256(encode(doc)).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.cache, args.out, args.fetch)


if __name__ == "__main__":
    main()
