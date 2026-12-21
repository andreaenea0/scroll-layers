"""Reproduce the four-mark PHerc. 332 interpolation study."""

import argparse
import json
from .ribbon_test import DEVELOPMENT, CONFIRMATION
from pathlib import Path
import numpy as np

from .ribbon import track_ct
from .ribbon_span import _geometry, track_span


def estimates(strip, start, end):
    """All inputs to each estimator. No interior reference is used."""
    t = np.linspace(0.0, 1.0, strip.shape[1])
    u = t[:, None]
    linear = (1.0 - u) * start + u * end
    left = track_ct(strip, start)
    right = track_ct(strip[:, ::-1], end)[::-1]
    both = (1.0 - u) * left + u * right
    # Give the baseline the same soft narrowing schedule as the guide.
    # Its midpoint and both exterior sections are otherwise unchanged.
    _, gap, _, taper, _ = _geometry(t, start, end, 0.5, 6.0)
    width = gap + taper * (np.abs(both[:, 1] - both[:, 0]) - gap)
    sign = np.sign(start[1] - start[0])
    taper_only = both.mean(axis=1, keepdims=True) + sign * width[:, None] * np.array([-0.5, 0.5])
    p, extra = track_span(strip, start, end, details=True)
    return {
        "linear": linear,
        "two_pass": both,
        "two_pass_taper": taper_only,
        "guide": extra["guide"],
        "no_center": track_span(strip, start, end, center=None),
        "span": p,
        "early": track_span(strip, start, end, center=0.4),
        "late": track_span(strip, start, end, center=0.6),
    }


def measures(pred, true, where):
    e = abs(pred[where] - true[where])
    other = abs(pred[where] - true[where, ::-1]) + 2 < e
    return dict(
        rows=len(e),
        near=int((e <= 2).sum()),
        both=int((e <= 2).all(1).sum()),
        far=int((e > 6).sum()),
        wrong=int(other.sum()),
        abs_err=float(e.sum()),
    )


def evaluate(cache, section):
    cases = []
    with np.load(Path(cache) / f"cuts{section:02d}.npz") as f:
        ids, stacks, starts, refs = (f[k] for k in ("index", "strips", "start", "truth"))
    for j, (key, x, a, truth) in enumerate(zip(ids, stacks, starts, refs, strict=True)):
        if tuple(key) != (section, j // 2, j % 2) or not np.array_equal(a, truth[0]):
            raise ValueError("Check sample order")
        paths = estimates(x, a, truth[-1])
        ring = np.arange(1, len(truth) - 1)
        mid = ring[np.abs(ring - len(truth) // 2) <= 16]
        all_metrics = {}
        for name, p in paths.items():
            if not np.isfinite(p).all() or not np.allclose(p[[0, -1]], truth[[0, -1]]):
                raise ValueError("Prediction missing or incompatible anchors")
            all_metrics[name] = dict(
                interior=measures(p, truth, ring), center=measures(p, truth, mid)
            )
        cases.append(all_metrics)
    return cases


def summarize(cases):
    answer = {}
    for name in cases[0]:
        sets = {}
        for region in ("center", "interior"):
            z = [r[name][region] for r in cases]
            q = {k: sum(r[k] for r in z) for k in z[0]}
            base = [r["span"][region]["both"] for r in cases]
            delta = (np.array(base) - [r["both"] for r in z]).reshape(-1, 2).sum(1)
            q.update(
                gains_to_span=int((delta > 0).sum()),
                losses_to_span=int((delta < 0).sum()),
                far_sites=int(np.asarray([r["far"] for r in z]).reshape(-1, 2).any(1).sum()),
                wrong_sites=int(np.asarray([r["wrong"] for r in z]).reshape(-1, 2).any(1).sum()),
            )
            sets[region] = q
        answer[name] = sets
    return answer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    sections = DEVELOPMENT if args.development else CONFIRMATION
    rows = []
    for i in sections:
        block = evaluate(args.cache, i)
        print(json.dumps(dict(section=i, counts=summarize(block))), flush=True)
        rows.extend(block)
    print(json.dumps(dict(section="all", counts=summarize(rows))), flush=True)


if __name__ == "__main__":
    main()
