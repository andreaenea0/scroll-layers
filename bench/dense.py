"""Reproduce the fine-grid gap benchmark. See docs/dense-plan.md."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from bench.dense_cases import Corpus, fingerprint
from scroll_layers.dense import _redistribute, interpolate, normals, repair

LABELS = ("rmse", "p95", "normal", "render", "far", "flips", "edge", "maximum", "pitch")
METHODS = ("plate", "arc", "ct", "joint")


def erase(q, n=33):
    a = q.copy()
    i, j = (np.asarray(a.shape[:2]) - n) // 2
    m = np.zeros(a.shape[:2], bool)
    m[i : i + n, j : j + n] = True
    a[m] = -1.0
    return a, m


def metrics(pred, ref, m, ct, origin):
    if not (np.array_equal(pred[~m], ref[~m]) and np.isfinite(pred).all()):
        raise ValueError("Check untouched vertices")
    ns = normals(pred)[m]
    nr = normals(ref)[m]
    dx = (pred.astype(float) - ref)[m]
    err = np.linalg.norm(dx, axis=1)

    def lengths(p):
        return np.concatenate(
            [
                np.linalg.norm(np.diff(p.astype(float), axis=k), axis=-1)[
                    (m[1:] | m[:-1]) if k == 0 else (m[:, 1:] | m[:, :-1])
                ]
                for k in range(2)
            ]
        )

    def render(q, n):
        loc = q[m][:, None, :] + np.array([-2.0, 0.0, 2.0])[None, :, None] * n[:, None, :]
        return map_coordinates(
            ct,
            ((loc - origin)[..., ::-1]).transpose(2, 0, 1),
            order=1,
            output=np.float64,
            cval=np.nan,
        )

    a = lengths(pred)
    b = lengths(ref)
    mae = abs(render(pred, ns) - render(ref, nr)).mean()
    return np.array(
        [
            np.sqrt((err**2).mean()),
            np.quantile(err, 0.95),
            np.median(abs((dx * nr).sum(-1))),
            mae,
            (err > 6).sum(),
            ((ns * nr).sum(-1) <= 0).sum(),
            abs(a - b).mean(),
            np.linalg.norm(pred[m] - ref[m], axis=-1).max(),
            abs(a / np.median(b) - 1).max(),
        ]
    )


def proposals(q, m, ct, origin):
    """The unknown vertices of q are set to -1 before entering this function."""
    base = interpolate(q, m)
    depth = repair(q, m, ct, origin, even=False)
    return dict(plate=base, arc=_redistribute(base, m), ct=depth, joint=repair(q, m, ct, origin))


def compare(ref, ct, origin, gap):
    q, m = erase(ref, gap)
    trial = proposals(q, m, ct, origin)
    values = {k: metrics(p, ref, m, ct, origin) for k, p in trial.items()}
    if not all(np.isfinite(v).all() for v in values.values()):
        raise ValueError("Nonfinite score (including out-of-window render)")
    return values


def export(rows, dest):
    with dest.open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["scroll", "crop", "method", *LABELS, "ct_sha256"])
        for (scroll, tag), (data, sha) in sorted(rows.items()):
            for name in METHODS:
                writer.writerow([scroll, tag, name, *map(float, data[name]), sha])


def summarize(rows):
    groups = defaultdict(list)
    for (scroll, _), (data, _) in sorted(rows.items()):
        groups[scroll].append([data[name] for name in METHODS])
    by_scroll = np.stack([np.mean(items, axis=0) for items in groups.values()])
    all_crops = np.concatenate(list(groups.values()))
    print(
        json.dumps(
            dict(
                scrolls=len(groups),
                crops=len(rows),
                columns=LABELS,
                equal_scroll=dict(zip(METHODS, by_scroll.mean(0).tolist())),
                wins_scroll=np.sum(by_scroll[:, -1] < by_scroll[:, 0], axis=0).tolist(),
                wins_crop=np.sum(all_crops[:, -1] < all_crops[:, 0], axis=0).tolist(),
                far_flips=dict(zip(METHODS, all_crops[:, :, 4:6].sum(0).astype(int).tolist())),
            ),
            allow_nan=False,
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("cohort", choices=("development", "small", "large"))
    parser.add_argument(
        "output", type=Path, help="New CSV path. A partial cohort is never written."
    )
    parser.add_argument(
        "--fetch", action="store_true", help="Allow downloads from the pinned public sources"
    )
    parser.add_argument(
        "--plan-only", action="store_true", help="Verify the crop list and exit before accessing CT"
    )
    parser.add_argument("--crop", help="Reproduce a single identified case for inspection")
    args = parser.parse_args()
    size = dict(development=0, small=55, large=107)[args.cohort]
    corpus = Corpus(args.cache, fetch=args.fetch)
    plan = corpus.plan(size)
    print(
        json.dumps(dict(cohort=args.cohort, crops=len(plan), sha256=fingerprint(plan))), flush=True
    )
    if args.plan_only:
        return
    if args.output.exists():
        raise FileExistsError(args.output)
    if args.crop is not None:
        plan = [r for r in plan if r["hash"] == args.crop]
        if len(plan) != 1:
            raise ValueError("Expected one matching crop")
    rows = {}
    for item, origin, stop, ref in corpus.tiles(plan):
        key = item["scroll"], item["hash"]
        try:
            ct = corpus.block(item["scan"], origin, stop)
            if ct.min() == ct.max():
                raise ValueError("Empty acquisition")
            scores = compare(ref, ct, origin, 77 if size == 107 else 33)
            rows[key] = (scores, hashlib.sha256(ct.tobytes()).hexdigest())
        except Exception as exc:
            raise RuntimeError(f"Unscored crop {key}") from exc
    if len(rows) != len(plan):
        raise ValueError("Incomplete cohort")
    export(rows, args.output)
    summarize(rows)


if __name__ == "__main__":
    main()
