"""Run both strict CT corrections on the separate PHerc0814 working example."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import tarfile
import time
from urllib.request import urlopen

import numpy as np
from scipy import ndimage as ndi
import tifffile

from scroll_layers.balance import balance
from scroll_layers.refit import refit
from scroll_layers.review import markers
from scroll_layers.scan import NativeScan
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from scroll_layers.volume import _HOST
from .overlap_trial import ROOT, digest, encode, errors, summary
from .refit_trial import revision

NAME = "vc-inpaint-trust-example-PHerc0814.tar.gz"
ASSET = "https://github.com/daskaersan/vc-inpaint-trust/releases/download/v0.1.0/"+NAME
CHECKSUM = "4b88a2d5a272a60a7d8cd9cf95e5596e53985d345cc73349ad1f0de8304e5ebc"
SCAN = f"https://{_HOST}/PHerc0814/volumes/20250804134230-9.362um-1.2m-113keV-masked.zarr"


def sources():
    files = ("scroll_layers/balance.py", "bench/refit_fifth.py")
    return dict(revision(), **{f: sha256((ROOT/f).read_bytes()).hexdigest() for f in files})


def package(cache, fetch):
    path = cache/NAME
    if not path.exists() and fetch:
        with urlopen(ASSET, timeout=90) as response:
            data = response.read(2812657)
        if sha256(data).hexdigest() != CHECKSUM:
            raise ValueError("Check PHerc0814 download")
        cache.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as file:
            file.write(data)
    if path.stat().st_size != 2812656:
        raise ValueError("Check PHerc0814 archive size")
    data = path.read_bytes()
    if sha256(data).hexdigest() != CHECKSUM:
        raise ValueError("PHerc0814 archive changed")
    return tarfile.open(fileobj=BytesIO(data), mode="r:gz")


def member(archive, name, channel):
    entry = archive.getmember(NAME[:-7]+"/"+name+".tifxyz/"+channel)
    if not entry.isfile() or not 1 <= entry.size <= 5000000:
        raise ValueError("Unexpected geometry member")
    data = archive.extractfile(entry).read()
    return json.loads(data) if channel == "meta.json" else tifffile.imread(BytesIO(data))


def grid(archive, name):
    meta = member(archive, name, "meta.json")
    if not np.allclose(meta["scale"], .05, rtol=0., atol=1e-6):
        raise ValueError("Check PHerc0814 trace resolution")
    p = np.stack([member(archive, name, k+".tif") for k in "xyz"], axis=-1).astype("f")
    if p.shape != (258, 950, 3):
        raise ValueError("Unexpected mesh dimensions")
    return p


def predict(cache, ct, out, fetch):
    with package(cache, fetch) as archive:
        base, fill = (grid(archive, k) for k in ("punched", "fill"))
        layer = member(archive, "fill", "inpaint_support.tif")
    scan = NativeScan(SCAN, ct, fetch=fetch)
    known = (base >= 0).all(-1)
    args = dict(pitch=20., support="strict")
    start = time.process_time()
    strict = refit(scan, base, fill, voxel_um=9.362, **args)
    adjusted = balance(scan, base, fill, strict, layer, **args)
    elapsed = time.process_time()-start
    report = dict(sources=sources(), asset=CHECKSUM, original=digest(base),
                  fill=digest(fill), original_points=int(known.sum()), process_s=elapsed, runs={})
    out.mkdir(parents=True)
    for k, p in (("original", base), ("fill", fill)):
        write_tifxyz(out/(k+".tifxyz"), p, (p >= 0).all(-1), pitch=(20., 20.), voxel_um=9.362)
    tifffile.imwrite(out/"inpaint_support.tif", layer, metadata=None)
    for mode, (q, ok, notes) in (("strict", strict), ("balanced", adjusted)):
        queue = []
        for d in notes:
            if d["status"] == "refined":
                y, x = d["peak_rc"]
                if known[y, x] or not ok[y, x] or np.array_equal(q[y, x], fill[y, x]):
                    raise ValueError("Marker outside proposal")
                queue.append(dict(xyz=q[y, x].tolist(), id=d["id"], row=y, col=x,
                                  max_shift=d["max_shift"]))
        queue.sort(key=lambda t: -t["max_shift"])
        item = report["runs"][mode] = dict(digest=digest(q), decisions=notes, review=queue)
        if queue:
            (out/(mode+".json")).write_bytes(encode(markers(queue, 100)))
        dest = out/(mode+".tifxyz")
        write_tifxyz(dest, q, ok, pitch=(20., 20.), voxel_um=9.362, metadata={"proposal": item})
        check, valid, info = read_tifxyz(dest)
        if (not np.array_equal(check, q) or not np.array_equal(valid, ok) or
                not np.array_equal(q[known], base[known]) or info["proposal"] != item):
            raise ValueError("Surface round trip failed")
    (out/"predictions.json").write_bytes(encode(report))


def score(cache, out):
    study = json.loads((out/"predictions.json").read_bytes())
    if study["sources"] != sources() or study["asset"] != CHECKSUM:
        raise ValueError("Different source or archive")
    with package(cache, False) as archive:
        base, fill, ref = (grid(archive, k) for k in ("punched", "fill", "unpunched"))
        support = member(archive, "fill", "inpaint_support.tif")
    known = (base >= 0).all(-1)
    valid = (ref >= 0).all(-1)
    removed = valid & ~known
    natural = ~valid & (fill >= 0).all(-1)
    labels, count = ndi.label(removed, np.ones((3, 3), bool))
    if (count != 20 or removed.sum() != 8820 or natural.sum() != 3686 or
            not np.array_equal(base[known], ref[known]) or digest(base) != study["original"]
            or digest(fill) != study["fill"] or (fill[removed] < 0.).any()):
        raise ValueError("Check published mask")
    target = np.where(valid[..., None], ref, np.nan)
    a = errors(target, fill, removed)
    result = dict(sources=sources(), archive=CHECKSUM, original=study["original"],
                  fill=study["fill"], holes=int(count), removed=int(removed.sum()),
                  natural=int(natural.sum()), process_s=study["process_s"], modes={})
    for mode, note in study["runs"].items():
        q, ok, info = read_tifxyz(out/(mode+".tifxyz"))
        if (digest(q) != note["digest"] or not np.array_equal(q[known], base[known])
                or info["proposal"] != note):
            raise ValueError("Saved proposal changed")
        missing = removed & ~ok
        q[missing] = fill[missing]
        b = errors(target, q, removed)
        per_gap = []
        for h in range(1, count+1):
            select = labels[removed] == h
            per_gap.append(dict(id=h, inpaint=summary(a[select], a[select]),
                                refit=summary(b[select], a[select])))
        moved = (q != fill).any(-1) & ok
        keep = support[removed] == 1
        result["modes"][mode] = dict(inpaint=summary(a, a), refit=summary(b, a), per_gap=per_gap,
                                    digest=note["digest"], n_review=len(note["review"]),
                                    decisions=sha256(encode(note["decisions"])).hexdigest(),
                                    moved=int(moved[removed].sum()), omitted=int(missing.sum()),
                                    moved_natural=int(moved[natural].sum()),
                                    proposed_natural=int(ok[natural].sum()),
                                    supported_inpaint=summary(a[keep], a[keep]),
                                    supported_refit=summary(b[keep], a[keep]))
    with (out/"results.json").open("xb") as file:
        file.write(encode(result))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--ct-cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.phase == "predict":
        predict(args.cache, args.ct_cache or args.cache, args.out, args.fetch)
    else:
        results = score(args.cache, args.out)
        for k, row in results["modes"].items():
            print(k, row["moved"], row["moved_natural"], row["n_review"])
            for name in ("inpaint", "refit"):
                t = row[name]
                print(name, t["n"], round(t["mean"], 4), t["over4"], t["over8"], t["new4"], t["new8"])


if __name__ == "__main__":
    main()
