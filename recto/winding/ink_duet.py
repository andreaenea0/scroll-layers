"""Evaluate the frozen Ink Cube variants at OneSheet Duet endpoints.

The model sees only the raw CT inside one crop and its transverse direction.
Only XYZ queries are read from the external evaluation pack. The official
scoring command runs separately, after prediction.
"""

import argparse
import hashlib
import io
import json
import sys
import urllib.request
import zipfile
from pathlib import Path

import numpy as np

from .disk_ct import volume
from .ink_841 import axis
from .ink_1447 import DIGEST
from .ink_1447 import fetch as fetch_reference
from .ink_rank import measure

URL = "https://github.com/praysimanjuntak/onesheet/releases/download/v0.4.0/onesheet-duet.zip"
SHA = "d6c1f768926dcdee536aef64c79282de1444139333444d50dacaab012433114a"


def package(path, online=False):
    if path.is_file():
        blob = path.read_bytes()
    elif online:
        with urllib.request.urlopen(URL, timeout=90) as f:
            blob = f.read(46199791)
    else:
        raise FileNotFoundError(path)
    if len(blob) != 46199790 or hashlib.sha256(blob).hexdigest() != SHA:
        raise ValueError("Check Duet v0.4.0 release digest")
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(blob)
    return path


def locations(src, k):
    with zipfile.ZipFile(src) as z:
        blob = z.read(f"onesheet/data/duet/pack/{k}-queries.npz")
    with np.load(io.BytesIO(blob), allow_pickle=False) as a:
        p = a["zyx"]
    if p.shape != ({"0841": 12738, "1447": 194679}[k], 2, 3) or not np.isfinite(p).all():
        raise ValueError("Check Duet endpoint list")
    return np.rint(p.reshape(-1, 3)).astype(int)


def inputs(cache, k, online):
    if k == "0841":
        v = volume("PHerc0841", "20250821151531", cache, online)
        return v, axis(cache / "benchmark841", online)
    v = volume("PHerc1447", "20250521151220", cache, online)
    key = "umbilicus.json"
    files = fetch_reference(cache / "benchmark1447", key, online)
    data = files.read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST[key]:
        raise ValueError("Check umbilicus")
    line = np.array(json.loads(data)["points_zyx"])
    return v, line


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    access = parser.add_mutually_exclusive_group(required=True)
    access.add_argument("--offline", type=Path)
    access.add_argument("--fetch", type=Path)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--scroll", nargs="+", choices=("0841", "1447"), default=["0841", "1447"])
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new output directory")
    from .ink_argus import reader

    online = bool(args.fetch)
    cache = args.fetch or args.offline
    src = package(cache / "onesheet-duet.zip", online)
    net = reader(args.weights, fetch=online)
    args.out.mkdir(parents=True)
    for k in args.scroll:
        q = locations(src, k)
        v, line = inputs(cache, k, online)

        def progress(i, total):
            if i % 10 == 0 or i == total:
                print(f"{k}  {i}/{total}", file=sys.stderr, flush=True)

        vals, details = measure(v, line, net, q, progress)
        for j, key in enumerate(["source", "rank", "mix"]):
            np.save(args.out / f"{k}-{key}.npy", vals[:, j].reshape(-1, 2), allow_pickle=False)
        print(json.dumps(dict(scroll=k, queries=len(q), **details)), flush=True)


if __name__ == "__main__":
    main()
