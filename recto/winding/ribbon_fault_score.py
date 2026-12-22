# SPDX-License-Identifier: MIT
"""Compare CT-only displacement fits, including the no-cut control."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from .ribbon_graph import Frame, interp


def score(ref, work, lower):
    cfg = json.loads((work / "camera.json").read_text())
    frame = Frame(cfg, 4)
    v = np.load(ref / ("reference-lower.npz" if lower else "reference-top.npz"), allow_pickle=False)[
        "ref"
    ]
    if len(v) != (161812 if lower else 155123):
        raise ValueError("Check reference region")
    indices = (v[:, :2] - frame.lo) / 4
    far = abs(v[:, 0]) >= 160
    if np.any(indices < 0) or np.any(indices > np.array(frame.shape) - 1):
        raise ValueError("Positions beyond chart")

    def assess(h):
        if h.shape != frame.shape:
            raise ValueError("Shape mismatch")
        err = abs(interp(h, indices) - v[:, 2])
        err[~np.isfinite(err)] = np.inf
        good = err <= 4

        def finite(x):
            return float(x) if np.isfinite(x) else None

        numbers = dict(
            vertices=len(v),
            hits4=int(good.sum()),
            within4=float(good.mean()),
            errors9=int((err >= 9).sum()),
            at_least9=float((err >= 9).mean()),
            far_vertices=int(far.sum()),
            far_hits=int(good[far].sum()),
            far_within4=float(good[far].mean()),
            median=finite(np.median(err)),
            p90=finite(np.percentile(err, 90)),
            worst=finite(err.max()),
            missing=int(np.sum(~np.isfinite(err))),
            anchor_residual=finite(np.max(abs(interp(h, frame.mc) - frame.m[:, 2]))),
            graph_digest=hashlib.sha256(h.tobytes()).hexdigest(),
        )
        return good, numbers

    original, b = assess(np.load(work / "before.npy", allow_pickle=False))
    _, ctrl = assess(np.load(work / "uncut.npy", allow_pickle=False))
    after = np.load(work / "after.npy", allow_pickle=False)
    prediction, q = assess(after)
    review = np.load(work / "review.npy", allow_pickle=False)
    if review.shape != after.shape or review.dtype != bool:
        raise ValueError("Check fracture flags")
    _, covered = assess(np.where(review, np.nan, after))
    return dict(
        region="lower" if lower else "upper",
        initial=b,
        uncut=ctrl,
        updated=q,
        mask_flagged=covered,
        flagged_grid_vertices=int(review.sum()),
        recovered=int((prediction & ~original).sum()),
        lost=int((original & ~prediction).sum()),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--lower", action="store_true")
    a = parser.parse_args()
    print(json.dumps(score(a.reference, a.work, a.lower), allow_nan=False))
