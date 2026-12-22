# SPDX-License-Identifier: MIT
"""Fixed 21-level search using only the publicly specified panel boxes."""
from pathlib import Path
import argparse, json
import numpy as np
from . import ink_window as window, ink_phase_testbed as bench
from . import ink_span_testbed as trial, ink_reread, read_one


def assess(name, data, folder, decision):
    obj, tensor, row, index, owner, q, central, get = data
    y = row["label"][row["known"]][index].astype(bool)
    results = {}
    union = np.zeros(len(q), bool)
    for d in decision["order"]:
        mesh, valid, prob = window.lookup(folder, d)
        dist, p = trial.base.measure(obj, mesh, prob, valid, q)
        hit = dist <= 4
        if d in decision["shortlist"]:
            union |= hit
        geo = trial.geometry(row["xyz"], row["known"], index, hit, owner, trial.PITCH[name])
        results[d] = dict(
            reached=int(hit.sum()),
            positive=int(y[hit].sum()),
            beyond8=int((dist > 8).sum()),
            largest_mm2=geo["largest_mm2"],
            adjusted=trial.base.ap_reached(y, p, hit),
        )
    return dict(
        panel=name,
        sites=len(y),
        ink=int(y.sum()),
        union_hits=int(union.sum()),
        union_ink=int(y[union].sum()),
        decision=decision,
        scores=results,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", choices=list(trial.PANEL))
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    if a.out.exists():
        p.error("Choose a new folder")
    name = a.panel
    data = bench.setup(name, a.cache, a.fetch)
    # The panel loader also prepares references for the later evaluator.
    # Only CT geometry, raw intensities and the public models go into build().
    obj, tensor = data[:2]
    get = data[-1]
    m7 = bench.m7_reader(name, a.cache, a.fetch) if name in bench.ACQUISITIONS else None
    model = read_one.load_reader("v3", a.cache, a.fetch, 1)
    a.out.mkdir(parents=True)
    (a.out / "boxes.json").write_text(json.dumps(obj.origins.tolist()) + "\n")
    for d in window.OFFSETS:
        r = window.build(obj, tensor, get, m7, model, a.out, d)
        print(d, r.get("rank_score", r.get("failure")), flush=True)
    dec = window.report(a.out, obj, trial.PANEL[name][0][:14])
    result = assess(name, data, a.out, dec)
    (a.out / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
