# SPDX-License-Identifier: MIT
"""Same Reader V3 on earlier Ink Slope meshes at all four mark counts."""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
from . import ink_tie_testbed as lab, ink_phase_testbed as bench
from . import read_one, read_one_testbed


def baseline(data, model, k):
    obj, tensor, row, index, owner, q, central, get = data
    marks = q[lab.pick(q, 12)[:k]]
    sheet = bench.starter(obj, tensor, marks)
    block, ok = obj.cut(sheet, get)
    prob = read_one.read(block, ok, model)
    score = read_one_testbed.score(data, sheet, ok, prob)
    score["block"] = hashlib.sha256(np.ascontiguousarray(block)).hexdigest()
    return score


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", choices=list(bench.trial.PANEL))
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    if a.out.exists():
        p.error("Use a new folder")
    data = bench.setup(a.panel, a.cache, a.fetch)
    model = read_one.load_reader("v3", a.cache, a.fetch, 1)
    a.out.mkdir(parents=True, exist_ok=False)
    for k in (1, 3, 6, 12):
        value = baseline(data, model, k)
        path = a.out / f"{a.panel}-slope{k}.json"
        with path.open("x") as f:
            json.dump(value, f, indent=2, allow_nan=False)
        print(k, value["adjusted"], flush=True)


if __name__ == "__main__":
    main()
