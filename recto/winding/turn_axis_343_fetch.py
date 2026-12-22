# SPDX-License-Identifier: MIT
"""Download the public, complete rectangular CT input for the PHerc. 343 test."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from http.client import IncompleteRead
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
from urllib.error import HTTPError
from urllib.request import urlopen

from .turn_axis_343 import blocks, HASHES, VOLUME, MESH

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
SHA256 = "2b222de044e986d3d858b7c469b5aa427cbcdf211ac6b93ab6c42011983d13eb"


def download(key, dest, limit, digest=None):
    if dest.is_file():
        data = dest.read_bytes()
    else:
        for i in range(4):
            try:
                with urlopen(BUCKET + key, timeout=60) as f:
                    data = f.read(limit + 1)
                break
            except HTTPError as exc:
                if (exc.code < 500 and exc.code != 429) or i == 3:
                    raise
            except (OSError, IncompleteRead):
                if i == 3:
                    raise
            time.sleep(2**i)
    if digest is not None:
        if len(data) > limit or hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check {key}")
    elif len(data) != limit:
        raise ValueError(f"Expected 128³ uint8 for {key}")
    if not dest.is_file():
        dest.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=dest.parent, delete=False) as f:
            f.write(data)
        Path(f.name).replace(dest)
    return data


def prepare(root, workers=4):
    for name, digest in HASHES.items():
        download(MESH + "/" + name, root / "mesh" / name, 6400000, digest)

    def chunk(k):
        key = "/".join(map(str, k))
        return download(VOLUME + "/" + key, root / "raw" / key, 128**3)

    h = hashlib.sha256()
    with ThreadPoolExecutor(workers) as pool:
        for data in pool.map(chunk, blocks()):
            h.update(data)
    if h.hexdigest() != SHA256:
        raise ValueError("Check CT data against the published aggregate digest")
    print(h.hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, choices=range(1, 9), default=4)
    args = p.parse_args()
    prepare(args.root, args.workers)
