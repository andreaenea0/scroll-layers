"""Crop native PHerc. 139 data for the Trace and HoloLock comparisons."""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np
from numcodecs import blosc

from recto.flow.volume import TILE, decode
from recto.stack.input import Scan
from recto.stack.refit_test import volume

from .restore import inputs

AXIS = (3100, 3450)
LOW = (1814, 4112, 5044)
HIGH = (2198, 4496, 5236)


def surface(v, lo, hi, dest=None):
    v.validate("m7")
    t = TILE["m7"]
    lo, hi = np.array(lo[::-1]), np.array(hi[::-1])
    if (lo < 0).any() or (hi > np.array(v.shape)).any():
        raise ValueError("Check bounds")
    shape = tuple(map(int, hi - lo))
    if dest is not None:
        dst = np.lib.format.open_memmap(dest, mode="w+", dtype="u1", shape=shape)
    else:
        dst = np.empty(shape, "u1")
    blocks = [range(a // t, (b - 1) // t + 1) for a, b in zip(lo, hi)]
    for ijk in product(*blocks):
        p = t * np.array(ijk)
        a = np.maximum(lo, p)
        b = np.minimum(hi, p + t)
        src = v.read("m7", "/".join(map(str, ijk)))
        fragment = 0 if src is None else decode(src, t)[tuple(map(slice, a - p, b - p))]
        dst[tuple(map(slice, a - lo, b - lo))] = fragment
    if dest is not None:
        dst.flush()
    return dst


def pilot(v, out):
    a = surface(v, (1372, 1722, 4992), (4828, 5178, 5184), out / "pilot.npy")
    (out / "axis.json").write_text(json.dumps([[4992, *AXIS], [5184, *AXIS]]) + "\n")
    return dict(shape=list(a.shape), sha256=hashlib.sha256(a).hexdigest())


def contact(v, out):
    b = surface(v, LOW, HIGH)
    a = volume(v, LOW[::-1], HIGH[::-1])
    np.savez(out / "contact.npz", ct=a, m7=b)
    info = dict(
        lo_xyz=list(LOW), voxel_um=v.pitch, umbilicus_data=dict(local_xy_at_z=[list(AXIS)] * len(a))
    )
    (out / "contact.json").write_text(json.dumps(info) + "\n")
    return dict(
        shape=list(a.shape),
        ct_sha256=hashlib.sha256(a).hexdigest(),
        m7_sha256=hashlib.sha256(b).hexdigest(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--contact-only", action="store_true", help="Skip the large Trace input")
    inputs(parser)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    blosc.set_nthreads(1)
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    info = dict(contact=contact(v, args.out))
    if not args.contact_only:
        info["pilot"] = pilot(v, args.out)
    result = json.dumps(info, indent=2, allow_nan=False)
    (args.out / "inputs.json").write_text(result + "\n", encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()
