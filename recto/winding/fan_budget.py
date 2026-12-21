"""Sensitivity to the export limit and the total proposed area on the PHerc. 1447 crop."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.stack.input import Scan

from .fan import PITCH, selected
from .fan_test import assess, exported, prepare
from .solver import faces


def area(q):
    r, c = np.where(faces(q))
    a = q[r, c].astype(float)
    b = q[r, c + 1] - a
    d = q[r + 1, c] - a
    t = q[r + 1, c + 1] - a
    return float(
        (np.linalg.norm(np.cross(b, t), axis=1) + np.linalg.norm(np.cross(t, d), axis=1)).sum()
        * 0.5
        * PITCH**2
    )


def prefix(root, cap):
    used = 0.0
    for name, q in exported(root):
        used += area(q)
        if used > cap:
            break
        yield name, q


def more(root):
    with np.load(root / "rays.npz", allow_pickle=False) as rec:
        table = {k: rec[k] for k in rec.files}
    rows = json.loads((root / "components.json").read_text())
    for k, q in selected(table, rows[:1600]):
        yield f"fan-{k + 1:04d}.tifxyz", q


def measured(ref, stream):
    totals = dict(area_cm2=0.0, grids=0, cells=0)

    def visit():
        for key, q in stream:
            totals["area_cm2"] += area(q)
            totals["grids"] += 1
            totals["cells"] += int(faces(q).sum())
            yield key, q

    report = assess(ref, visit())
    return dict(**totals, summary=report["summary"], targets=report["targets"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fan", type=Path, required=True)
    parser.add_argument("--holo", type=Path, required=True, help="Original 80 exports")
    parser.add_argument("--all", type=Path, help="Directory with original HoloLock 1600 exports")
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--atlas", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    ref = prepare(Scan(1447, args.fetch, online=True), args.atlas)
    cap = sum(area(q) for _, q in exported(args.holo))
    print("area cap", cap, flush=True)

    def save(name, g):
        value = measured(ref, g)
        value["area_cap_cm2"] = cap
        (args.out / (name + ".json")).write_text(
            json.dumps(value, indent=2, allow_nan=False) + "\n"
        )
        print(name, value["grids"], value["area_cm2"], flush=True)

    save("capped", prefix(args.fan, cap))
    if args.all:
        from .data import read_xyz

        paths = sorted(args.all.glob("*/x.tif"))
        if len(paths) != 1600:
            raise ValueError("Check number of HoloLock exports")
        save("all-holo", ((p.parent.name, read_xyz(p.parent).astype("f4")) for p in paths))
        save("all-fan", more(args.fan))


if __name__ == "__main__":
    main()
