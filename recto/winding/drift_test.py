"""Apply the same CT correction to both methods on either matched volume."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from recto.stack.input import Scan
from recto.stack.refit_test import volume

from . import drift, fan_test, sweep_test
from .data import sha
from .fan import CT, HIGH, LOW

LO139 = (1356, 1706, 4976)
HI139 = (4844, 5194, 5200)
SHA139 = "dbb354cd98e2edbc58c9a6e81a0fa6b64fb7ced4c6739fa70d42a2a16f62b7ab"


def axis1447(z):
    return np.column_stack([np.full(len(z), 1120), 1180 - 840 * (z - LOW[2]) / 1535]) + LOW[:2]


def crop(v, path, scroll):
    lo, hi, digest = (LO139, HI139, SHA139) if scroll == 139 else (LOW, HIGH, CT)
    shape = tuple((np.array(hi) - lo)[::-1])
    if not path.exists():
        a = volume(v, lo[::-1], hi[::-1])
        if hashlib.sha256(a).hexdigest() != digest:
            raise ValueError("Check CT download")
        with path.open("xb") as f:
            np.save(f, a, allow_pickle=False)
        del a
    ct = np.load(path, mmap_mode="r", allow_pickle=False)
    if (
        ct.shape != shape
        or ct.dtype != np.uint8
        or not ct.flags.c_contiguous
        or hashlib.sha256(ct).hexdigest() != digest
    ):
        raise ValueError("Check raw CT crop")
    return ct, lo


def inputs(source, method):
    if method in ("trace", "sweep"):
        for key, _ in sweep_test.ordered(source, method == "trace"):
            yield key, sweep_test.grid(key, source)
    else:
        yield from fan_test.exported(source)


def score(v, source, method, atlas, raw, lo):
    is139 = method in ("trace", "sweep")
    ax = (3100, 3450) if is139 else axis1447
    targets = sweep_test.targets(v, atlas) if is139 else fan_test.prepare(v, atlas)
    details = {}

    def corrected():
        for key, q in inputs(source, method):
            out, description = drift.adjust(q, raw, lo, ax)
            details[key] = dict(raw_sha=sha(q), **description)
            yield key, out

    result = fan_test.assess(targets, corrected(), registered=37 if is139 else 3)
    result["details"] = details
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=["sweep", "trace", "fan", "holo"])
    parser.add_argument("source", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument(
        "--ct", type=Path, required=True, help="Raw CT box downloaded here if missing"
    )
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    if args.report.exists():
        parser.error("Use a new report")
    if args.build:
        drift.build()
    scroll = 139 if args.method in ("trace", "sweep") else 1447
    v = Scan(scroll, args.fetch, online=True)
    ct, lo = crop(v, args.ct, scroll)
    result = score(v, args.source, args.method, args.atlas, ct, lo)
    with args.report.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
