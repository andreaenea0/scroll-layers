"""Read the two pinned, public PHerc.9B numerical comparison packages.

Only geometry, masks and selection records are needed. Never extract the
archives or invoke code from them. See DATA_SOURCES.md for the credits.
"""
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import tarfile
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
import tifffile


NINE = "3008-evidence.zip"
TRUST = "vc-inpaint-trust-heldout-2026-12.tar.gz"
ARCHIVES = {
    NINE: (
        "https://raw.githubusercontent.com/alexthimonier/villa/"
        "9f296e2cf88501fadb0c1aec0a4feef74c8cb523/validation/inpaint-9b/"+NINE,
        "14f56104bc70b7edd163ee1103bdffd9d81f827ffefeb6cfa98b01b3ad7480c2",
    ),
    TRUST: (
        "https://github.com/daskaersan/vc-inpaint-trust/releases/download/v0.1.0/"+TRUST,
        "5ac277013b2e20124ee30f7a2b2e6388d40bde7d816340d125aa9c8052230428",
    ),
}
PITCH = 1./.0555787037037037


def read_public(cache, name, fetch):
    url, digest = ARCHIVES[name]
    path = Path(cache)/name
    limit = 54_000_000
    if not path.is_file() and fetch:
        with urlopen(url, timeout=90) as response:
            data = response.read(limit+1)
        if len(data) > limit or sha256(data).hexdigest() != digest:
            raise ValueError("Unexpected public comparison data")
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as file:
            file.write(data)
    if path.is_symlink() or path.stat().st_size > limit:
        raise ValueError("Check archive path and size")
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError("Comparison archive digest mismatch")
    return BytesIO(data)


def member(tar, name):
    if ".." in name or not name.endswith((".json", ".tif", ".npy")):
        raise ValueError("Expected public metadata, mask or TIFF")
    info = tar.getmember("vc-inpaint-trust-heldout-2026-12/"+name)
    if not info.isfile() or not 1 <= info.size <= 14_000_000:
        raise ValueError("Unexpected public entry")
    return BytesIO(tar.extractfile(info).read())


def grid(tar, directory):
    return np.stack([tifffile.imread(member(tar, directory+"/"+k+".tif"))
                     for k in "xyz"], axis=-1).astype("<f4")


def windows(cache, fetch):
    """Derive every disc location from the published design and remove all 38.

    Before preparing any donor index, apply every participant mask for both
    groups, on that mask's own source. The only overlap retained is between
    separate traces. No hidden target array is read out of a window here.
    """
    cases = {}
    centers = {}
    with ZipFile(read_public(cache, NINE, fetch)) as packet:
        for group, design in (("new", "heldout9"), ("repeat", "replication")):
            plan = json.loads(packet.read("3008-evidence/design/"+design+"/trial.json"))
            raw = packet.read("3008-evidence/"+group+".npz")
            with np.load(BytesIO(raw), allow_pickle=False) as data:
                for r in plan:
                    key = r["tag"]
                    mask = data[key+"_mask"].astype(bool)
                    off = data[key+"_off"].astype("<f4")
                    y, x = np.array(mask.shape)//2
                    yy, xx = np.indices(mask.shape)
                    if (key in cases or r["sid"] == r["other"] or
                            not np.array_equal(mask, (yy-y)**2+(xx-x)**2 <= r["r"]**2) or
                            int(mask.sum()) != r["n"] or off.shape != mask.shape+(3,)):
                        raise ValueError("Check published window design")
                    original = off.copy()
                    original[mask] = -1.
                    cases[key] = (group, r["sid"], r["other"], original, off, mask)
                    centers[key] = (int(r["row"]-y), int(r["col"]-x))
    if (len(cases) != 38 or sum(int(c[-1].sum()) for c in cases.values()) != 6946
            or sum(c[0] == "repeat" for c in cases.values()) != 14):
        raise ValueError("Incomplete comparison")
    donors = {}
    with tarfile.open(fileobj=read_public(cache, TRUST, fetch), mode="r:gz") as source:
        for ident in sorted({i for c in cases.values() for i in c[1:3]}):
            p = grid(source, "data/seg/PHerc0009B/"+ident+"/unpunched.tifxyz")
            for key, (_, sid, _, _, _, mask) in cases.items():
                if sid == ident:
                    a, b = centers[key]
                    if min(a, b) < 0:
                        raise ValueError("Disc outside source")
                    p[a:a+mask.shape[0], b:b+mask.shape[1]][mask] = -1.
            donors[ident] = p

    for key, (_, sid, _, original, _, mask) in cases.items():
        a, b = centers[key]
        p = donors[sid][a:a+mask.shape[0], b:b+mask.shape[1]]
        known = (p >= 0.).all(-1)
        if np.any(known & mask) or not np.array_equal(p[known], original[known]):
            raise ValueError("Disc origin or axes mismatch")
    return cases, donors


@lru_cache(maxsize=2)
def evaluation_arrays(cache, group):
    if group not in ("new", "repeat"):
        raise ValueError(group)
    with ZipFile(read_public(cache, NINE, False)) as packet:
        raw = packet.read("3008-evidence/"+group+".npz")
    with np.load(BytesIO(raw), allow_pickle=False) as data:
        return {k: data[k] for k in data.files if k.endswith(("_ref", "_off", "_mask",
                                                              "_rim", "_direct", "_transfer"))}
