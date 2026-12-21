"""Evaluate ink ranking on five scrolls from the same unmarked seed in two M7 tracers."""

import argparse
import json
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from sklearn.metrics import average_precision_score, roc_auc_score

from recto.stack.atlas_eval import Collector
from recto.stack.layer_test import load_reader, predict

from . import strokes
from .disk import grid
from .disk import predict as follow
from .disk_ct import render, volume


def refselect(root, i):
    data = pq.read_table(
        root / f"{i}.parquet", columns=["label", "points_zyx", "normals_zyx"]
    ).to_pylist()
    p = []
    tag = []
    normals = []
    for r in data:
        if r["label"] not in ("ink", "no_ink"):
            continue
        pos = np.asarray(r["points_zyx"])[:, ::-1].astype(float)
        p.append(pos)
        normals.append(np.asarray(r["normals_zyx"])[:, ::-1].astype(float))
        tag.extend([int(r["label"] == "ink")] * len(pos))
    w = np.concatenate(p)
    n = np.concatenate(normals)
    q, j, ids = np.unique(w, axis=0, return_index=True, return_inverse=True)
    lo = np.ones(len(q), np.int8)
    hi = np.zeros(len(q), np.int8)
    np.minimum.at(lo, ids, tag)
    np.maximum.at(hi, ids, tag)
    ok = hi == lo
    return q[ok], n[j[ok]], hi[ok]


def annotations(root, i):
    sites = strokes.data(root, i)
    xyz, n, ink = refselect(root, i)
    length = np.linalg.norm(n, axis=1)
    if not np.isfinite(n).all() or length.min() < 0.5:
        raise ValueError("Check normals")
    n = n / length[:, None]
    tree = cKDTree(xyz)
    for j, s in enumerate(sites):
        seed = s["seed"]
        ix = np.array(sorted(tree.query_ball_point(seed, 112)))
        ix = ix[np.linalg.norm(xyz[ix] - seed, axis=-1) >= 24]
        y = ink[ix]
        if len(y) == 0 or not y.min() == 0 or not y.max() == 1:
            raise ValueError("Expected both labels")
        yield j, s, xyz[ix], n[ix], y


def mask_type(block, origin, p, n):
    """Diagnostic, used only after fitting. One local M7 run is a weak isolation proxy."""
    a = p[:, None] + n[:, None] * np.arange(-10, 11)[None, :, None]
    q = ndi.map_coordinates(block, (a - origin)[..., ::-1].transpose(2, 0, 1), order=0) > 0
    runs = (np.diff(q.astype("i1"), axis=1, prepend=np.int8(0)) == 1).sum(1)
    return (runs == 1) & (q.sum(1) <= 8) & q[:, 8:13].any(1)


def pair(peer, site):
    key = strokes.origin_key(site)
    seed = site["seed"]
    block, origin = peer.box(key, seed - 150, seed + 150)
    axes, uv, h, ok = peer.trace(block, seed - origin)
    mesh = peer.xyz_map(seed, axes, uv, h["fused"])
    a = np.where(ok[..., None], mesh, -1.0).astype("<f4")
    _, z, keep, _, _ = follow(block, seed - origin, axes)
    return axes, [a, grid(seed, axes, z, keep)], block, origin


def ap(y, value):
    """If the method declines a positive, it contributes no precision increment."""
    hit = value >= 0
    count = int(y[hit].sum())
    a = average_precision_score(y[hit], value[hit]) * count / y.sum() if count else 0.0
    return dict(
        ap_seen=float(a),
        ap=float(average_precision_score(y, value)),
        auc=float(roc_auc_score(y, value)),
        support=int(hit.sum()),
        positive=count,
    )


def result(y, values, dist, isolated):
    common = (values >= 0).all(axis=0)
    near = common & (dist <= 4.0).all(axis=0)
    out = dict(
        n=len(y),
        ink=int(y.sum()),
        common=int(common.sum()),
        near=int(near.sum()),
        isolated=int(isolated.sum()),
    )
    for i, name in enumerate(("seed", "disk")):
        d = dist[i]
        t = ap(y, values[i])
        t["within2"] = int((d <= 2).sum())
        t["above8"] = int((np.isfinite(d) & (d > 8)).sum())
        for key, m in [("common", common), ("near", near), ("isolated", isolated)]:
            if min(int(y[m].sum()), int(m.sum() - y[m].sum())) >= 10:
                s = ap(y[m], values[i, m])
                t[key] = s["ap_seen"]
            else:
                t[key] = None
        out[name] = t
    return out


def study(v, net, site, p, n, y, fit):
    axes, meshes, block, origin = fit
    seed = site["seed"]
    delta = (p - seed) @ axes.T
    row, col = np.rint(delta[:, [1, 0]] + 191.5).astype(int).T
    values = []
    distances = []
    rays = Collector(p - 24 * n, n, np.full(len(p), 48.0), output=True)
    try:
        for mesh in meshes:
            layers, ok, _, _ = render(v, mesh, seed, axes)
            a = predict(net, layers, ok)
            values.append(a[row, col])
            distances.append(strokes.distances(rays, mesh, len(y)))
    finally:
        rays.close()
    scores = result(y, np.array(values), np.array(distances), mask_type(block, origin, p, n))
    scores.update(pixels=int(len(np.unique(row * 384 + col))))
    return scores


def run(root, cache, weights, dest, peer):
    peer.CACHE = cache
    dest.mkdir(exist_ok=True, parents=True)
    net = load_reader(weights)
    for i in range(len(strokes.FILES)):
        for j, s, p, n, y in annotations(root, i):
            target = dest / f"{i}-{j:02d}.json"
            if target.exists():
                continue
            v = volume(s["scroll"], s["volume"], cache, True)
            f = pair(peer, s)
            r = study(v, net, s, p, n, y, f)
            report = dict(canvas=i, stroke=j, scroll=s["scroll"], **r)
            target.with_suffix(".tmp").write_text(
                json.dumps(report, indent=2, allow_nan=False) + "\n"
            )
            target.with_suffix(".tmp").replace(target)
            print(i, j, r["n"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    import ridge

    if args.build:
        strokes.build()
    run(args.labels, args.cache, args.weights, args.out, ridge)


if __name__ == "__main__":
    main()
