"""Keep a named level-zero CT acquisition attached to seeds and guided surfaces."""
import json
from pathlib import Path
import sys

import numpy as np

from .frames import native_frame
from .points import _unique
from .scan import NativeScan
from .volume import _HOST, _SCAN, local_array


def canonical(value):
    """Normalize the two supported hosts without accessing the network."""
    match = _SCAN.fullmatch(value) if isinstance(value, str) else None
    if match is None or ".." in match[2]:
        raise ValueError("Expected a Vesuvius level-zero S3 volume URL")
    return f"https://{_HOST}/{match[1]}/volumes/{match[2]}/0"


def prompt_url(record):
    return canonical(record["volume_url"]) if "volume_url" in record else None


def rim_frame(path, identifier):
    info = json.loads((Path(path)/"meta.json").read_bytes(), object_pairs_hook=_unique)
    frame = native_frame(info, identifier)
    urls = set()
    for doc in (info, info.get("trace", {})):
        if not isinstance(doc, dict):
            continue
        for key in ("volume_url", "level0_url"):
            if doc.get(key) is not None:
                urls.add(canonical(doc[key]))
    acquisition = info.get("acquisition")
    if isinstance(acquisition, str) and acquisition.startswith("https://"):
        urls.add(canonical(acquisition))
    if len(urls) > 1:
        raise ValueError("Conflicting public acquisitions on the same rim")
    if urls:
        frame["volume_url"] = urls.pop()
    return frame


def add_copy_option(parser):
    parser.add_argument("--local-copy-of", metavar="URL",
                        help="attest a local copy of this exact native acquisition without a cache")


class CheckedCopy(NativeScan):
    """Compare every used local block with its named counterpart in an offline cache."""

    def __init__(self, source, cache, path):
        super().__init__(source, cache, fetch=False)
        self.local = local_array(path)
        if tuple(self.local.shape) != self.shape:
            raise ValueError("Local and cached level-zero CT dimensions disagree")

    def _read(self, key, src):
        block = np.asarray(self.local[src])
        if block.dtype != np.uint8 or not np.array_equal(block, super()._read(key, src)):
            raise ValueError(f"Local CT differs from the named acquisition at ZYX block {key}")
        return block


def select(args, source):
    """Return CT, its public URL if known, and how a local binding was checked."""
    volume = args.volume or source
    if not isinstance(volume, str) or not volume:
        raise ValueError("Supply --volume or a prompt with volume_url")
    if "://" in volume:
        if args.local_copy_of is not None:
            raise ValueError("--local-copy-of requires an explicit local --volume")
        name = canonical(volume)
        if source and name != source:
            raise ValueError("Selected CT differs from the requested acquisition")
        if not args.cache:
            raise ValueError("Supply --cache for a public volume")
        scan = NativeScan(name, args.cache, fetch=args.fetch, workers=args.workers)
        return scan, name, None

    if args.fetch:
        raise ValueError("--fetch is only for a public volume")
    if args.local_copy_of is not None:
        if not source or canonical(args.local_copy_of) != source:
            raise ValueError("--local-copy-of must match the input's named acquisition")
        if args.cache:
            raise ValueError("Remove --local-copy-of to check the local CT against --cache")
        print("Warning: local CT identity is declared by the operator. "
              "No voxel comparison was made.", file=sys.stderr)
        return local_array(volume), source, "operator-declared"
    if source:
        if not args.cache:
            raise ValueError("Named acquisition. Use --cache to compare local blocks, or explicitly "
                             "confirm the native frame with --local-copy-of "+source)
        return CheckedCopy(source, args.cache, volume), source, "cached-blocks"
    return local_array(volume), None, None
