"""Acquire or verify the public PHerc. 211 development strip and its three references."""

import argparse
import hashlib
import http.client
import json
from pathlib import Path
import tempfile
import time
import urllib.request
from .folio_211 import MESH_HASH, PREFIX, SCORES

BASE = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0211/"
VOLUME = "volumes/20250821151803-9.362um-1.2m-113keV-masked.zarr/0/"
SEGMENT = "segments/20261028201525-crop1711-lines123-v9/"
GRID = "mesh/20261028201525-on-20250821151803-9.362um.tifxyz/"
DIGEST = "65b46c64dc29669c5f75ba52bfb7e6206642470117a1708e7a16bf308670bfcb"
# Y index, first X, end X (excluded). This is the CT cache footprint, fixed
# across four Z blocks. The score for the fit never uses a geometry mask.
ROW_RANGES = [
    (23, 26, 29),
    (24, 23, 30),
    (25, 21, 31),
    (26, 19, 31),
    (27, 18, 32),
    (28, 18, 26),
    (28, 29, 32),
    (29, 18, 28),
    (29, 29, 33),
    (30, 19, 34),
    (31, 20, 34),
    (32, 23, 34),
    (33, 28, 34),
]


def blocks():
    for z in range(67, 71):
        for y, left, right in ROW_RANGES:
            for x in range(left, right):
                yield z, y, x


def get(path, remote, fetch, size=None, digest=None):
    if path.is_file():
        blob = path.read_bytes()
    elif not fetch:
        raise FileNotFoundError(path)
    else:
        for pause in [0, 2, 6, 12, 24]:
            if pause:
                time.sleep(pause)
            try:
                with urllib.request.urlopen(BASE + remote, timeout=100) as f:
                    if f.status != 200:
                        raise ValueError("Check HTTP response")
                    blob = f.read(10_000_000)
                break
            except (OSError, http.client.IncompleteRead) as err:
                if pause == 24 or getattr(err, "code", 0) in (401, 403):
                    raise
    if size and len(blob) != size:
        raise ValueError("Incorrect file size " + str(path))
    if digest and hashlib.sha256(blob).hexdigest() != digest:
        raise ValueError("Digest mismatch " + str(path))
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
            src = Path(tmp) / "input"
            src.write_bytes(blob)
            path.hardlink_to(src)
    return blob


def prepare(root, fetch=False):
    scan = root / "local.zarr"
    seg = root / "segment"
    meta = json.loads(get(scan / ".zarray", VOLUME + ".zarray", fetch))
    expected = dict(
        shape=[19416, 7948, 7948],
        chunks=[128] * 3,
        dtype="|u1",
        fill_value=0,
        order="C",
        filters=None,
        dimension_separator="/",
        compressor=None,
        zarr_format=2,
    )
    if meta != expected:
        raise ValueError("Check original PHerc. 211 CT metadata")
    for c, h in zip("xyz", MESH_HASH):
        key = GRID + c + ".tif"
        get(seg / key, SEGMENT + key, fetch, digest=h)
    for suffix, h in SCORES.values():
        key = "ink-detection/" + PREFIX + suffix + ".tif"
        get(seg / key, SEGMENT + key, fetch, digest=h)
    sha = hashlib.sha256()
    for i, zyx in enumerate(blocks(), 1):
        key = "/".join(map(str, zyx))
        sha.update(get(scan / key, VOLUME + key, fetch, size=128**3))
        if i % 50 == 0:
            print("Checked", i, "of 468 CT blocks", flush=True)
    if sha.hexdigest() != DIGEST:
        raise ValueError("Check CT block digest. Use a fresh cache if needed.")
    print("Verified", i, "CT blocks,", sha.hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, help="Use a dedicated folder, not an existing Zarr volume")
    p.add_argument(
        "--fetch", action="store_true", help="Fetch missing inputs from the open data bucket"
    )
    args = p.parse_args()
    prepare(args.folder, args.fetch)
