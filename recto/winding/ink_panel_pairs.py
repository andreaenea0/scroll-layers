# SPDX-License-Identifier: MIT
"""Compare supplied and raw-cube centre scores within short panel-grid offsets."""

import argparse
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

from . import ink_panels as panels


def adjacent(known, ink, xyz, fields, step):
    indices = np.arange(known.size).reshape(known.shape)
    pos, neg = [], []
    for axis in (0, 1):
        a = np.swapaxes(indices, 0, axis)
        lo, hi = a[:-step].ravel(), a[step:].ravel()
        mask = known.flat[lo] & known.flat[hi] & (ink.flat[lo] != ink.flat[hi])
        lo, hi = lo[mask], hi[mask]
        pos.append(np.where(ink.flat[lo], lo, hi))
        neg.append(np.where(ink.flat[lo], hi, lo))
    p = np.concatenate(pos)
    q = np.concatenate(neg)
    flat = xyz.reshape(-1, 3).astype(float)
    distances = np.linalg.norm(flat[p] - flat[q], axis=1)
    result = {}
    for key, scores in fields.items():
        diff = scores.flat[p] - scores.flat[q]
        result[key] = dict(
            correct=int((diff > 0).sum()),
            ties=int((diff == 0).sum()),
            order=float(np.mean((diff > 0) + 0.5 * (diff == 0))),
        )
    return dict(pairs=len(p), median_voxels=float(np.median(distances)), results=result)


def report(row, fields):
    known = row["known"]
    ink = row["label"]
    xyz = row["xyz"]
    fields = dict(fields)
    fields["increasing_z"] = xyz[..., 2].astype(float)
    fields["decreasing_z"] = -fields["increasing_z"]
    ranks = {}
    for k, s in fields.items():
        v = s[known]
        y = ink[known]
        if s.shape != known.shape or not np.isfinite(v).all():
            raise ValueError(f"Bad panel scores for {k}")
        ranks[k] = dict(ap=float(average_precision_score(y, v)), auc=float(roc_auc_score(y, v)))
    return dict(
        surface=ranks,
        along_grid={
            str(k): adjacent(known, ink, xyz, fields, k)
            for k in (4, 8, 16, 32, 64)
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("original", type=Path)
    parser.add_argument("matched", type=Path)
    parser.add_argument("--reader", choices=("v3", "v4", "v3-face", "argus-face"), default="v4",
                        help="Label the second predictions directory in the output")
    args = parser.parse_args()
    for name in panels.PANEL:
        row = panels.record(args.cache / "panels", name, False)
        scores = {k: row[k][0] for k in ("plain", "contrast")}
        for key, folder in (("argus", args.original), (args.reader, args.matched)):
            scores[key] = np.load(folder / f"{name}.npy", allow_pickle=False)[0]
        print(json.dumps({name: report(row, scores)}, allow_nan=False))


if __name__ == "__main__":
    main()
