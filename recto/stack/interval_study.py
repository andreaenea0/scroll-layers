"""Evaluate the interval solver on the public Scroll Between protocol.

Requires HTC682/scroll-between on PYTHONPATH. See intervals.md for the pinned revision.
"""

import argparse
import csv
from pathlib import Path

import numpy as np

from .intervals import estimate


def sample(lo, hi, cache, key):
    import between
    import scroll_data as io

    a, b = io.read(lo), io.read(hi)
    x, y = between.bracket(a, b), between.bracket(b, a)
    return x, y, io.sample(x, cache, key), io.sample(y, cache, key)


def fit(x, y, u, v, k):
    import between

    a, b = between.solve(x, u, k), between.solve(y, v, k)
    good = between.confirm(a, b)
    ours, _ = estimate(x, y, u, v, k)
    return a.estimate, good, ours


def compare(case, x, peer, good, ours, reference):
    group, scroll, lo, hi, refs = case
    for j, key in enumerate(refs):
        if key is None:
            continue
        row = x.intersect(reference(key))
        valid = (row > 0) & (row < x.width)
        for label, mask in [("all", valid), ("supported", valid & good[:, j])]:
            target = dict(
                group=group,
                scroll=scroll,
                lo=lo,
                hi=hi,
                slot=j + 1,
                ref=key,
                subset=label,
                n=int(mask.sum()),
            )
            for method, data in [("between", peer), ("intervals", ours)]:
                error = abs(data[mask, j] - row[mask])
                if not np.isfinite(error).all() or not len(error):
                    raise ValueError(f"Invalid target: {target}")
                for name, value in [
                    ("mae", round(float(error.mean()), 8)),
                    ("within2", int((error <= 2).sum())),
                    ("over8", int((error > 8).sum())),
                    ("within4", int((error <= 4).sum())),
                    ("median", round(float(np.median(error)), 6)),
                    ("p90", round(float(np.percentile(error, 90)), 6)),
                ]:
                    target[method + "_" + name] = value
            yield target


def benchmark(cache):
    import reproduce
    import scroll_data as io

    for case in reproduce.CASES[:11]:
        group, scroll, low, high, refs = case
        print(group, scroll, low, high, flush=True)
        a, b, u, v = sample(
            io.mesh_dir(cache, scroll, low),
            io.mesh_dir(cache, scroll, high),
            cache,
            io.m7_key(scroll),
        )
        result = fit(a, b, u, v, len(refs))
        yield from compare(case, a, *result, lambda w: io.read(io.mesh_dir(cache, scroll, w)))


def report(rows):
    for group, groups in [
        ("development", ("development",)),
        ("transfer+extension", ("transfer", "extension")),
        ("all", ("development", "transfer", "extension")),
    ]:
        for label in ("all", "supported"):
            subset = [r for r in rows if r["group"] in groups and r["subset"] == label]
            if not subset:
                continue
            n = sum(r["n"] for r in subset)
            print(group, label, len(subset), "targets,", n, "intersections")
            for name in ("between", "intervals"):
                m = np.array([r[name + "_mae"] for r in subset])
                micro = sum(r[name + "_mae"] * r["n"] for r in subset) / n
                print(
                    f"{name}: mean {m.mean():.6f}, pooled {micro:.6f}, <=2 {sum(r[name + '_within2'] for r in subset)}, >8 {sum(r[name + '_over8'] for r in subset)}"
                )
            print(
                "intervals lower MAE:",
                sum(int(r["intervals_mae"] < r["between_mae"]) for r in subset),
            )


def save(rows, path):
    rows = list(rows)
    with path.open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    report(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--out", type=Path, default=Path("intervals.csv"))
    args = p.parse_args()
    save(benchmark(args.cache), args.out)


if __name__ == "__main__":
    main()
