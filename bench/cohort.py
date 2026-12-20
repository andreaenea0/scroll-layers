"""Paired geometry report on the 216-start external ATLAS sample."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import aggregate


_BLOCKS = "6a62f51bb715fae018922ee36c0465fc6e6b78ac4586f794cda9750ac8820746"


def report(blocks, methods, draws=10000):
    names = list(methods)
    if not names or any(set(table) != set(blocks) for table in methods.values()):
        raise ValueError("Methods must cover exactly the external cohort")
    if type(draws) is not int or draws < 1:
        raise ValueError("A positive number of bootstrap draws is required")
    if len(blocks) != 216:
        raise ValueError("Expected 216 starts")
    labels = sorted({k.split("-")[0] for k in blocks})
    if len(labels) != 15:
        raise ValueError("Expected 15 scrolls")
    data = []
    summary = {}
    groups = []
    for label in labels:
        ids = sorted(k for k in blocks if k.split("-")[0] == label)
        columns = {n: [table[k] for k in ids] for n, table in methods.items()}
        for n in names:
            for k, row in zip(ids, columns[n], strict=True):
                aggregate._validate(row, f"{k}/{n}")
        groups.append(columns)
        summary[label] = {n: aggregate._summary(columns[n]) for n in names}
        loc = np.array([blocks[k] for k in ids], dtype=int)
        if loc.shape != (len(ids), 3):
            raise ValueError("Three block coordinates required")
        g = np.unique(loc, return_inverse=True, axis=0)[1]
        scores = np.array([[r["coverage"] for r in columns[n]] for n in names])
        data.append((scores.T, g.ravel()))
    stats = {}
    for n in names:
        rows = [v[n] for v in summary.values()]
        stats[n] = aggregate._pooled(aggregate._combine(rows, aggregate._COUNTS))
        stats[n]["active_scrolls"] = sum(row["usable"] > 0 for row in rows)
    boot = {k: aggregate._resampled_means(data, draws, k == "block") for k in ("patch", "block")}
    observed = np.stack([x.mean(axis=0) for x, _ in data])
    pairs = {}
    for n in names[1:]:
        delta = aggregate._intervals(observed, boot, 0, names.index(n))
        common = [aggregate._shared(g, n, names[0]) for g in groups]
        delta["common"] = aggregate._combine(common, {"n"})
        delta["common"]["scrolls"] = sum(c["n"] > 0 for c in common)
        pairs[n] = delta
    return dict(summary=stats, pairs=pairs, scrolls=summary, blocks=sum(int(b.max())+1 for _, b in data),
                draws=draws)


def render(doc):
    methods = list(doc["summary"])
    def pct(x, decimals=2):
        return "—" if x is None else f"{100*x:.{decimals}f}%"

    def interval(x):
        return f"[{100*x[0]:+.2f}, {100*x[1]:+.2f}]"

    lines = ["# External ATLAS check on 216 starts from 15 additional scrolls", "",
             "The default solver used six development scrolls. Its optional filter was explored "
             "on those six and the seven published comparison scrolls. This table uses a separate "
             "geometry-based selection on the remaining 15. Two also have a separate native TIFXYZ "
             "check. Sample sizes vary by scroll. PHerc1451 has only two starts. Each scroll gets "
             "the same weight for coverage and reverse precision.", "",
             "| Method | Coverage | Reverse precision | Starts with faces | Active scrolls | Distant faces | Pooled rate | Folded |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for n, v in doc["summary"].items():
        lines.append(f"| {n} | {pct(v['coverage'])} | {pct(v['reverse'])} | "
                     f"{v['usable']}/{v['starts']} | {v['active_scrolls']}/15 | "
                     f"{v['distant']}/{v['predicted']} | {pct(v['pooled_off'], 3)} | {v['folded']} |")
    lines.extend(["", "## Paired coverage differences in percentage points", "",
                  f"The table reports {methods[0]} minus each alternative. Intervals use {doc['draws']:,} "
                  f"paired draws within scrolls by start and by occupied spatial cube "
                  f"({doc['blocks']} cubes of side 1,024 voxels). The last two columns use only "
                  "starts with central faces for both methods. A dash means some scrolls had no "
                  "eligible starts for that statistic.", "",
                  "| Alternative | Difference | 95% by start | 95% by block | Shared starts | Shared scrolls | Filter precision | Alternative precision |",
                  "|---|---:|---:|---:|---:|---:|---:|---:|"])
    for n, v in doc["pairs"].items():
        c = v["common"]
        lines.append(f"| {n} | {100*v['change']:+.2f} | {interval(v['patch'])} | {interval(v['block'])} | "
                     f"{c['n']} | {c['scrolls']}/15 | {pct(c['candidate'])} | {pct(c[n])} |")
    lines.extend(["", "## All scrolls", "",
                  "| Scroll | Starts | " + " | ".join(methods) + " |",
                  "|---|---:|" + "---:|"*len(methods)])
    for label, rows in doc["scrolls"].items():
        lines.append(f"| {label} | {rows[methods[0]]['starts']} | " +
                     " | ".join(pct(rows[n]["coverage"]) for n in methods) + " |")
    lines.extend(["", "Entries in this last table are coverage. The reference is an existing mesh. "
                  "These percentages do not certify sheet identity or text recovery. "
                  "[Filter plan](fiber-plan.json) · [Data and licenses](../DATA_SOURCES.md)"])
    return "\n".join(lines)+"\n"


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--blocks", type=Path, default=Path("evidence/external-blocks.json"))
    cli.add_argument("--primary", type=Path, default=Path("evidence/external-default.json"))
    cli.add_argument("--filtered", type=Path, default=Path("evidence/external-fiber.json"))
    cli.add_argument("--native", type=Path, help="Native comparison results for exactly the same 216 IDs")
    cli.add_argument("--json", type=Path, help="New file to write the full report")
    args = cli.parse_args(argv)

    def read(path):
        return json.loads(path.read_bytes(), object_pairs_hook=aggregate._unique_pairs)

    if hashlib.sha256(args.blocks.read_bytes()).hexdigest() != _BLOCKS:
        raise ValueError("Block IDs differ from the study cohort")
    methods = {"Fiber check": read(args.filtered), "Default": read(args.primary)}
    if args.native:
        rows = read(args.native)
        for key, name in (("villa", "Villa 0.50"), ("refit", "CT refit"), ("accepted", "CT accept")):
            methods[name] = {k: v[key] for k, v in rows.items()}
    result = report(read(args.blocks), methods)
    if args.json:
        with args.json.open("x", encoding="utf-8") as f:
            json.dump(result, f, allow_nan=False, indent=2)
            f.write("\n")
    print(render(result), end="")


if __name__ == "__main__":
    main()
