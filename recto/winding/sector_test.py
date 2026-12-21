"""Reproduce the geometry and optional Reader checks for the one-point PHerc. 139 sector."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.stack.atlas_eval import Collector
from recto.stack.input import Scan
from recto.stack.layer_test import load_reader, predict

from .anchor import ensure, layers, pick
from .anchor_reader import cases, crop, offset, read_labels, reference
from .chart_reader import label_points, score, xy_frame
from .front import build
from .restore import inputs
from .sector_point import propose
from .solver import frame, inside
from .sweep import compile_sweep
from .unroll import xyz


def metric(chart, p, n):
    if chart is None:
        return [0] * 7
    g = xyz(*chart, 0, len(chart[0]))
    t = Collector(p - 24 * n, n, np.full(len(p), 48.0), output=True)
    try:
        hits = t.read(g)
    finally:
        t.close()
    h = hits[abs(hits["cosine"]) >= 0.6]
    v = h["ray"]
    e = abs(h["depth"] - 24)
    dist = np.full(len(p), np.inf)
    np.minimum.at(dist, v, e)
    low = dist.copy()
    low.fill(np.inf)
    high = np.full(len(p), -np.inf)
    close = e <= 8
    np.minimum.at(low, v[close], h["depth"][close])
    np.maximum.at(high, v[close], h["depth"][close])
    return [
        int(np.isfinite(dist).sum()),
        *[int((dist <= k).sum()) for k in (1, 2, 4, 8)],
        int(((dist > 8) & np.isfinite(dist)).sum()),
        int((high - low > 0.05).sum()),
    ]


def evaluate(site, v, ref, folder, net=None, labels=None):
    j, i, y, x, *_ = site
    z = y - offset(i)
    c = x - offset(i)
    point = label_points(ref, np.array([z]), np.array([c]))[0]
    ensure(v, folder, point)
    old, _ = pick(folder, point)
    result = propose(v, point)
    new = result[0] if result is not None else None
    r, t = np.indices((81, 81))
    p = label_points(ref, z + (r - 40) * 4, c + (t - 40) * 4)
    n = frame(p, inside(p), 1.2)
    if not (inside(p).all() and (np.linalg.norm(n, axis=-1) > 0.999).all()):
        raise ValueError("Check geometry reference")
    p = p.reshape(-1, 3).astype(float)
    n = n.reshape(-1, 3).astype(float)
    g = dict(site=j, winding=i, anchor=metric(old, p, n), sector=metric(new, p, n))
    if net is not None:
        valid, ink = crop(labels, site)
        g.update(supervised=len(ink), ink=int(ink.sum()))
        if new is not None:
            pos, d, ok = xy_frame(new, point, new[0].shape[1] // 2)
            estimates = {"sector": predict(net, layers(v, pos, d, ok), ok)}
            u, w = np.where(valid)
            points = label_points(ref, u + z - 159.5, w + c - 159.5)
            g["reader"] = score(new, point, points, ink, estimates)["scores"]["sector"]
    return g


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--survey", type=Path, required=True)
    parser.add_argument(
        "--mesh", type=Path, help="Existing native mesh root as in the Reader V4 protocol"
    )
    parser.add_argument("--weights", type=Path)
    parser.add_argument("--labels", type=Path)
    parser.add_argument("--build", action="store_true")
    inputs(parser)
    args = parser.parse_args()
    if bool(args.weights) != bool(args.labels):
        parser.error("Pass both --weights and --labels or neither")
    if args.build:
        compile_sweep()
        build()
    args.out.mkdir(parents=True)
    net = load_reader(args.weights) if args.weights else None
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    for group in ("original", "native", "aligned"):
        last = None
        for site in cases(group):
            j, i, *_ = site
            if last != i:
                ref = reference(v, i, args.mesh)
                labels = read_labels(args.labels, i) if net is not None else None
                last = i
            rec = evaluate(site, v, ref, args.survey, net, labels)
            (args.out / f"{j}.json").write_text(json.dumps(rec, indent=2, allow_nan=False) + "\n")
            print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
