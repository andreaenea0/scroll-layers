# SPDX-License-Identifier: MIT
"""Score the fixed sign panel, reading reference positions only at evaluation."""

import argparse
import json
from pathlib import Path
import numpy as np
from .ink_signs import Canvas, COUNTS
from .sign_judge import predictor, run

METHODS = ("curved", "plane", "constant", "minus4", "plus4")


def reference(c, index, shape):
    """Match normalized pixel centers in the original published display box."""
    low, high = np.reshape(c.rows[index]["box_yx"], (2, 2))
    loc = (np.moveaxis(np.indices(shape), 0, -1) + 0.5) / shape
    q = c.orient(loc) * (high - low) + low - 0.5
    p, d, valid = c.points(q.reshape(-1, 2))
    return p[valid], d[valid], valid


def summary(depth, delta):
    z = np.concatenate(depth)
    u = np.concatenate(delta)
    return dict(valid=len(z), within4=int((z <= 4).sum()), fraction4=float((z <= 4).mean()),
                depth_median=float(np.median(z)), depth_p90=float(np.percentile(z, 90)),
                position_median=float(np.median(u)),
                median_sign_fraction=float(np.median([(e <= 4).mean() for e in depth])))


def load(canvases, source, method):
    scores, depth, delta, parts = [], [], [], []
    failures = 0
    for c in canvases:
        folder = source / str(c.number)
        start = len(depth)
        for i in range(COUNTS[c.number-1]):
            kind = "plane" if method == "constant" else method
            with np.load(folder / f"{i:02d}-{kind}.npz", allow_pickle=False) as data:
                m = data["score"]
                if m.ndim != 2 or max(m.shape) != 128 or not np.isfinite(m).all():
                    raise ValueError("Check sign score")
                if method == "constant":
                    scores.append(np.zeros_like(m))
                    continue
                scores.append(m)
                p, d, valid = reference(c, i, m.shape)
                xyz = data["zyx"].reshape(-1, 3)[valid]
                if bool(data["failed"]):
                    failures += 1
                    depth.append(np.full(len(p), np.inf))
                    delta.append(np.full(len(p), np.inf))
                    continue
                if not np.isfinite(xyz).all():
                    raise ValueError("Invalid estimated coordinates")
                depth.append(np.abs(((xyz - p) * d).sum(-1)))
                delta.append(np.linalg.norm(xyz - p, axis=-1))
        if start < len(depth):
            parts.append(dict(canvas=c.number, **summary(depth[start:], delta[start:])))
    geometry = None
    if depth:
        geometry = dict(**summary(depth, delta), canvases=parts, failures=failures)
    return scores, geometry


def measure(canvases, infer, source):
    out = {}
    for kind in METHODS:
        scores, geometry = load(canvases, source, kind)
        out.update(run(canvases, infer, kind, scores))
        out[kind]["geometry"] = geometry
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("script", type=Path)
    parser.add_argument("judge", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    a = parser.parse_args()
    canvases = [Canvas(a.cache, k) for k in range(1, 7)]
    infer = predictor(a.script, a.judge, a.threads)
    print(json.dumps(measure(canvases, infer, a.source), allow_nan=False))


if __name__ == "__main__":
    main()
