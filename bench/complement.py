"""Evaluate the incremental value of a second, independent extension proposal.

Each switch chooses a whole patch. The only decision inputs are the central
face counts computed on outputs in the two matching 13 x 37 frames. These
counts can be computed without any reference. No per-face score is used to
decide. Use grid verification to check the count convention directly.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from . import aggregate, cohort, sources
from scroll_layers.proposals import central, choose


def combine(primary, secondary, policy):
    if not primary or primary.keys() != secondary.keys():
        raise ValueError("Both inputs must cover all the same starts")
    counts = {}
    for key in sorted(primary):
        first, extra = primary[key], secondary[key]
        for side in (first, extra):
            aggregate._validate(side, key)
        counts[key] = (first["predicted"], extra["predicted"])
    keys = [k for k, pair in counts.items() if choose(*pair, policy)]
    selected = dict(primary)
    selected.update((k, secondary[k]) for k in keys)
    return selected, keys


def verify_grids(primary, secondary, native, fiber):
    if not native or not fiber:
        raise ValueError("Supply both grid directories")
    for key in sorted(primary):
        if "/" in key or "\\" in key or ".." in key:
            raise ValueError("Unexpected start key")
        with np.load(native/"records"/key/"grid.npz", allow_pickle=False) as g:
            first, a = g["accepted_xyz"], g["accepted_ok"]
        with np.load(fiber/"predictions"/(key+".npz"), allow_pickle=False) as g:
            extra, b = g["xyz"], g["valid"]
        if not np.allclose(first[0, ::6], extra[0, ::6], rtol=0., atol=.01):
            raise ValueError(f"{key} mismatched starter")
        if (primary[key]["predicted"] != central(first, a)
                or secondary[key]["predicted"] != central(extra, b)):
            raise ValueError(f"{key} count mismatch")


def compare(first, fiber, starts=None, blocks=None, villa=None):
    if (starts is None) == (blocks is None):
        raise ValueError("Provide starts or block IDs")
    result = {}
    for policy in ("rescue", "longer"):
        scores, changed = combine(first, fiber, policy)
        if starts is not None:
            if not villa or villa.keys() != first.keys():
                raise ValueError("Missing Villa scores")
            rows = {k: {"villa": villa[k], "accepted": v, "fiber": fiber[k]} for k, v in first.items()}
            doc = aggregate.evaluate(starts, rows, candidate=scores, name=policy)
            pair = doc["comparisons"]["accepted"]
        else:
            doc = cohort.report(blocks, {policy: scores, "accepted": first, "fiber": fiber})
            pair = doc["pairs"]["accepted"]
        alt = [fiber[k] for k in changed]
        base = [first[k] for k in changed]
        result[policy] = dict(
            changed=changed, n=len(changed), change=pair,
            overall={key: doc["summary"][key] for key in (policy, "accepted", "fiber")},
            switched=dict(after=aggregate._summary(alt), before=aggregate._summary(base)) if alt else None,
            scrolls={key: {m: row[m] for m in (policy, "accepted", "fiber")}
                     for key, row in doc["scrolls"].items()})
    return result


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=aggregate._unique_pairs)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path)
    p.add_argument("--native", type=Path, help="scores.json from the CPU rerun")
    p.add_argument("--fiber", type=Path, required=True)
    p.add_argument("--external", type=Path, help="frozen external-blocks.json for the 216 sites")
    p.add_argument("--native-grids", type=Path)
    p.add_argument("--fiber-grids", type=Path)
    p.add_argument("--json", type=Path, required=True)
    a = p.parse_args(argv)
    starts = blocks = None
    if a.external:
        if not a.native:
            p.error("External comparison requires --native")
        import hashlib
        if hashlib.sha256(a.external.read_bytes()).hexdigest() != cohort._BLOCKS:
            raise ValueError("Unexpected external blocks")
        blocks = read(a.external)
        rows = read(a.native)
    else:
        if not a.cache:
            p.error("Published comparison requires --cache")
        doc, baseline = sources.protocol(a.cache)
        starts = doc["starts"]
        rows = read(a.native) if a.native else baseline["results"]
    primary = {k: q["accepted"] for k, q in rows.items()}
    secondary = read(a.fiber)
    if a.native_grids or a.fiber_grids:
        verify_grids(primary, secondary, a.native_grids, a.fiber_grids)
    report = compare(primary, secondary, starts=starts, blocks=blocks,
                     villa={k: q["villa"] for k, q in rows.items()})
    report.update(verified_grids=bool(a.native_grids), native=bool(a.native), sites=len(rows))
    with a.json.open("x", encoding="utf-8") as file:
        json.dump(report, file, allow_nan=False, indent=2)
        file.write("\n")


if __name__ == "__main__":
    main()
