# SPDX-License-Identifier: MIT
"""Additional AUC summaries of previously computed Ink Cube profiles."""
import json
from pathlib import Path
import sys
import numpy as np


def roc_auc(labels, scores):
    """Mean fraction of negatives lower than each positive, half credit for ties."""
    blank = np.sort(scores[~labels])
    a = np.searchsorted(blank, scores[labels], side="left")
    b = np.searchsorted(blank, scores[labels], side="right")
    return float((a + b).mean() / (2 * len(blank)))


def evaluate(folder):
    rows = {}
    for i, count in enumerate([30905, 18750, 10558]):
        with np.load(folder / f"profile-{i}.npz", allow_pickle=False) as t:
            p = t["prob"].astype(float)
            y = t["ink"]
            if p.shape != (27, count) or y.dtype != bool or not np.isfinite(p).all():
                raise ValueError("Check profiles")
            if not np.array_equal(t["offsets"], np.arange(-13, 14)):
                raise ValueError("Check depth order")
            w = np.exp(-0.5 * (np.arange(-4, 5) / 2.0) ** 2)
            fields = {
                "max4": p[9:18].max(0), "max2": p[11:16].max(0),
                "mean2": p[11:16].mean(0), "mean3": p[10:17].mean(0),
                "mean4": p[9:18].mean(0), "gauss2": np.average(p[9:18], axis=0, weights=w),
            }
            rows[str(t["segment"])] = {k: roc_auc(y, v) for k, v in fields.items()}
    if len(rows) != 3:
        raise ValueError("Three distinct segments required")
    return dict(segments=rows, macro={k: sum(q[k] for q in rows.values()) / 3 for k in fields})


if __name__ == "__main__":
    print(json.dumps(evaluate(Path(sys.argv[1])), indent=2, allow_nan=False))
