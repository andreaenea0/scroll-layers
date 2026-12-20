"""Reconstruct the external ATLAS starter set and verify the study plan.

This is a metadata-only bridge between the main evaluation environment and
the optional model replay. The full manifest is kept in the user's cache.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import development, sources
from scroll_layers.volume import PublicScan


SOURCE_DIGEST = "90d84a8615f123775a90ca3bbfcf734b1010fd8ba24e064bc5bdc76186b9d63c"
SPLIT_DIGEST = "f27f9a81daef6c56a419225e58b953498c28da5ee3cf15941e6bca3631a61450"


def encode(value):
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def digest(value):
    return hashlib.sha256(encode(value)).hexdigest()


def validate(starts):
    if (len(starts) != 216 or len({s["scroll"] for s in starts.values()}) != 15
            or digest(starts) != SOURCE_DIGEST or digest(sources.prompts(starts)) != SPLIT_DIGEST):
        raise ValueError("These are not the planned external prompts and source locations")


def blocks(starts):
    """Provide enough information for paired resampling without copying the prompts."""
    validate(starts)
    return {k: (np.floor(np.array(v["seed"][3])/1024).astype(int)).tolist()
            for k, v in starts.items()}


def acquisitions(starts, cache):
    validate(starts)
    scans = {}
    for key, s in starts.items():
        name = s["scroll"]
        scan = PublicScan(s["volume_url"], cache)
        meta = dict(shape_zyx=list(scan.shape), level0_url=scan.base)
        if scans.setdefault(name, meta) != meta:
            raise ValueError(f"{key} has a different acquisition")
    return scans


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--fetch", action="store_true", help="permit ATLAS downloads")
    cli.add_argument("--blocks", type=Path, help="optionally export 1024-voxel block IDs")
    args = cli.parse_args(argv)
    starts = development.external(args.cache, fetch=args.fetch)
    validate(starts)
    if args.blocks:
        with args.blocks.open("xb") as f:
            f.write(encode(blocks(starts))+b"\n")
    path = args.cache/"external.json"
    if path.exists():
        if json.loads(path.read_bytes()) != starts:
            raise ValueError("Manifest path already in use")
    else:
        with path.open("xb") as f:
            f.write(encode(starts)+b"\n")
    print(path, len(starts), digest(starts))


if __name__ == "__main__":
    main()
