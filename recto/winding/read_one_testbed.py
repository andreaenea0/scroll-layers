# SPDX-License-Identifier: MIT
"""Compare frozen readers on the three one-mark sheets, without refitting geometry."""
import argparse, hashlib, json
from pathlib import Path
import time
import numpy as np
from . import ink_phase_testbed as bench, read_one
from .ink_phase_testbed import trial


def fitted(name, data, m7):
    obj, tensor, row, index, owner, q, central, get = data
    marks = central[:1]
    mesh = bench.starter(obj, tensor, marks)
    sheet, meta = bench.fitted(obj, mesh, marks, get, m7)
    block, ok = obj.cut(sheet, get)
    return sheet, block, ok


def pairs(known, index, y, keep, p):
    ids = np.full(known.shape, -1, "i4")
    i, j = np.where(known)
    ids[i[index], j[index]] = np.arange(len(index))
    count = both = 0
    wins = 0.0
    for grid in (ids, ids.T):
        a, b = grid[:-4], grid[4:]
        mask = (a >= 0) & (b >= 0)
        a, b = a[mask], b[mask]
        diff = y[a] != y[b]
        count += int(diff.sum())
        use = diff & keep[a] & keep[b]
        both += int(use.sum())
        a, b = a[use], b[use]
        v = np.where(y[a], p[a] - p[b], p[b] - p[a])
        wins += float((v > 0).sum() + 0.5 * (v == 0).sum())
    return dict(count=count, reached=both, wins=wins)


def score(data, sheet, valid, prob):
    obj, tensor, row, index, owner, q, central, get = data
    d, p = trial.base.measure(obj, sheet, prob, valid, q)
    reached = d <= 4
    y = row["label"][row["known"]][index].astype(bool)
    ap = trial.base.ap_reached(y, p, reached)
    pos = int(y[reached].sum())
    return dict(
        n=len(index),
        ink=int(y.sum()),
        reached=int(reached.sum()),
        positive=pos,
        adjusted=ap,
        conditional=ap * int(y.sum()) / pos if pos else None,
        pairs=pairs(row["known"], index, y, reached, p),
        score_sha256=hashlib.sha256(np.ascontiguousarray(prob)).hexdigest(),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", choices=list(trial.PANEL))
    p.add_argument("output", type=Path)
    p.add_argument("--cache", required=True, type=Path)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    if a.output.exists():
        p.error("Choose a new file")
    name = a.panel
    data = bench.setup(name, a.cache, a.fetch)
    m7 = bench.m7_reader(name, a.cache, a.fetch) if name in bench.ACQUISITIONS else None
    sheet, block, valid = fitted(name, data, m7)
    report = dict(panel=name, block=hashlib.sha256(np.ascontiguousarray(block)).hexdigest(), methods={})
    methods = report["methods"]
    maps = []
    for version in ("v3", "v4", "argus"):
        model = read_one.load_reader(version, a.cache, a.fetch, 1)
        for face in (False, True):
            t = time.monotonic()
            value = read_one.read(block, valid, model, face=face)
            stat = score(data, sheet, valid, value)
            key = version + ("_face" if face else "_plain")
            methods[key] = stat
            if face:
                maps.append(value)
            print(key, stat["adjusted"], round(time.monotonic() - t, 2), flush=True)
        del model
    methods["mean"] = score(data, sheet, valid, np.mean(maps, axis=0))
    with a.output.open("x") as f:
        json.dump(report, f, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
