# SPDX-License-Identifier: MIT
"""Within-plane rank test on the three public HTC682 panels, using all mixed planes."""
import argparse
import json
from pathlib import Path
import numpy as np


def conditional(data, fields, subdivisions=1):
    known = data["known"]
    ink = data["label"][known].astype(bool)
    z = data["xyz"][..., 2][known].astype(float)
    if not np.isfinite(z).all() or subdivisions < 1:
        raise ValueError("Check native depths and bin width")
    plane = np.rint(z * subdivisions).astype(int)
    scores = {k: a[known] for k, a in fields.items()}
    scores["decreasing_z"] = -z
    scores["rounded_z"] = -plane
    if not all(np.isfinite(s).all() for s in scores.values()):
        raise ValueError("Nonfinite center scores")
    wins = dict.fromkeys(scores, 0)
    ties = dict.fromkeys(scores, 0)
    count = mixed = pairs = 0
    order = np.argsort(plane, kind="stable")
    for group in np.split(order, 1 + np.flatnonzero(np.diff(plane[order]))):
        positive = group[ink[group]]
        negative = group[~ink[group]]
        if not len(positive) or not len(negative):
            continue
        count += len(group)
        mixed += 1
        pairs += len(positive) * len(negative)
        for k, a in scores.items():
            b = np.sort(a[negative])
            lo = np.searchsorted(b, a[positive], side="left")
            hi = np.searchsorted(b, a[positive], side="right")
            wins[k] += int(lo.sum())
            ties[k] += int((hi-lo).sum())
    if not pairs:
        raise ValueError("No mixed planes")
    return dict(mixed=mixed, sites=count, pairs=pairs, results={
        k: dict(wins=wins[k], ties=ties[k], order=(wins[k]+ties[k]*0.5)/pairs)
        for k in scores
    })


def main():
    from .ink_panels import record, PANEL
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("v3", type=Path)
    parser.add_argument("face", type=Path)
    parser.add_argument("argus", type=Path)
    parser.add_argument("argus_face", type=Path)
    args = parser.parse_args()
    for name in PANEL:
        data = record(args.cache / "panels", name, False)
        fields = {k: data[k][0] for k in ("plain", "contrast")}
        for key in ("v3", "face", "argus", "argus_face"):
            v = np.load(getattr(args, key)/(name+".npy"), allow_pickle=False)
            fields[key] = v[0]
        print(json.dumps({name: {str(k): conditional(data, fields, k) for k in (1, 10)}},
                         allow_nan=False))


if __name__ == "__main__":
    main()
