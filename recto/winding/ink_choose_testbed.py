# SPDX-License-Identifier: MIT
"""Evaluate approximate clicks without changing reconstructions or reader outputs."""
import argparse, json
from pathlib import Path
import numpy as np
from . import ink_choose as select, ink_cycle_testbed as cycle, ink_phase_testbed as bench
from . import ink_window_testbed as wt, ink_window as window


def choices(name, obj, q, central, folder):
    rows = [dict(site=None, shift=0)]
    marks = [central[0]]
    if name in bench.ACQUISITIONS:
        for i in cycle.choose(obj, q, central):
            for d in [0, -2, 2, -4, 4]:
                marks.append(q[i] + obj.ax[2] * d)
                rows.append(dict(site=i, shift=d))
    matches = select.choose(folder, obj, marks)
    return [dict(a, **b) for a, b in zip(rows, matches)]


def assess(name, data, folder):
    obj, tensor, row, index, owner, q, central, get = data
    rows = choices(name, obj, q, central, folder)
    free = window.select(folder)
    scores = wt.assess(name, data, folder, free)
    if free["order"] and any(c["free"] != free["order"][0] for c in rows):
        raise ValueError("Check reference-free control")
    scores.pop("decision")
    scores["choices"] = rows
    return scores


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", choices=list(bench.trial.PANEL))
    p.add_argument("folder", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    data = bench.setup(a.panel, a.cache, a.fetch)
    with (a.folder / "choices-test.json").open("x") as f:
        json.dump(assess(a.panel, data, a.folder), f, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
