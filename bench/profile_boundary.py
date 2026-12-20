"""Preserve all intended cases and label unsupported sites in a secondary analysis."""

import argparse
import hashlib
from pathlib import Path

import numpy as np

from bench.profile_match import export, m7, stats
from bench.profile_set import coarse_tiles
from recto.winding.data import sample
from scroll_layers.dense import interpolate
from scroll_layers.profile_match import propose

UNSUPPORTED = {"02-16", "03-07", "00-53", "00-34", "00-36", "00-07"}


class OutsideScan(Exception):
    pass


def bounded(scan, q, m):
    """If the requested window exceeds native support, return no proposal."""

    def read(points):
        if (points < 0).any() or (points >= np.array(scan.shape[::-1]) - 1).any():
            raise OutsideScan()
        return sample(scan, "m7", points)

    try:
        return propose(q, m, read)
    except OutsideScan:
        return None


def matched(cache, fetch, diagnostic=False):
    scans = {}
    skipped = set()
    for scan, key, ref, m in coarse_tiles(cache, fetch):
        if scan not in scans:
            scans[scan] = m7(cache, scan, fetch)
        q = ref.copy()
        q[m] = -1.0
        p0 = interpolate(q, m)
        try:
            candidate = bounded(scans[scan], q, m)
        except ValueError as exc:
            if not diagnostic or str(exc) != "No intensity signal in requested patch":
                raise
            candidate = None
        if candidate is None:
            if scan != "PHerc1447-20250521151220":
                raise ValueError("Unexpected missing support")
            skipped.add(key)
            print("Unsupported by M7, scoring plate on both sides", scan, key, int(m.sum()))
            candidate = p0
        # The unchanged plate here is an accounting convention only.
        for method, p in (("plate", p0), ("flow", candidate)):
            yield [
                scan,
                key,
                int(m.sum()),
                method,
                *stats(p, ref, m),
                hashlib.sha256(p.astype("<f4").tobytes()).hexdigest(),
            ]
    expected = UNSUPPORTED | ({"00-05", "00-13"} if diagnostic else set())
    if skipped != expected:
        raise ValueError("Changed native support")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument(
        "--diagnostic",
        action="store_true",
        help="Include the two all-zero profiles as abstentions after both earlier tests stopped",
    )
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    rows = list(matched(args.cache, args.fetch, args.diagnostic))
    export(rows, "irregular", args.output)
    n = 8 if args.diagnostic else 6
    print(f"233 intended placements, {233 - n} profile matches, {n} unchanged controls")


if __name__ == "__main__":
    main()
