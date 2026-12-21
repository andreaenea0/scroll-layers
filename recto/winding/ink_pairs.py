"""Evaluate ink attribution on two separately labelled windings in PHerc. 1447."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .ink_1447 import map_pixels, pin, read
from .ink_tiles import evaluate

OMIT = {
    58: ((3072, 1536), (3072, 2048), (3072, 1024)),
    60: ((1536, 3072), (1536, 3584), (3072, 1536)),
}


def lattice(root, k, step):
    grid, scale, m, ink = read(root, k)
    r, c = np.where(m[::step, ::step] >= 100)
    r *= step
    c *= step
    p, n, ok = map_pixels(grid, scale, m.shape, r, c)
    used = np.zeros(len(r), bool)
    for i, j in OMIT[k]:
        used |= (r >= i) & (r < i + 512) & (c >= j) & (c < j + 512)
    return p[ok], n[ok], (ink[r, c] >= 128)[ok], used[ok], r[ok], c[ok]


def columns(root, *, complement=False):
    """Match geometry before looking at ink. Each endpoint can appear only once."""
    a, na, ya, ua, ra, ca = lattice(root, 58, 4)
    b, nb, yb, ub, rb, cb = lattice(root, 60, 2)
    d, j = cKDTree(b).query(a, distance_upper_bound=32.0)
    i = np.flatnonzero((d >= 10) & (d < 32))
    j = j[i]
    # Reciprocal nearest points, with the full lattice retained during search.
    ok = cKDTree(a).query(b[j])[1] == i
    v = (b[j].astype(float) - a[i]) / d[i, None]
    ok &= (np.abs((na[i] * v).sum(1)) >= 0.94) & (np.abs((nb[j] * v).sum(1)) >= 0.94)
    # Partition by whole tiles, including unsampled pixels in the original benchmark.
    ok &= (ua[i] | ub[j]) == complement
    i, j = i[ok], j[ok]
    if len(j) != len(np.unique(j)):
        raise AssertionError("Reused point")
    return dict(
        p=np.stack([a[i], b[j]], 1).astype(float),
        n=np.stack([na[i], nb[j]], 1).astype(float),
        y=np.stack([ya[i], yb[j]], 1),
        distance=d[i],
        rc=np.stack([ra[i], ca[i], rb[j], cb[j]], 1),
    )


def reversals(pair):
    """Match nearby columns whose positive labels exchange sides, without replacement."""
    y = pair["y"]
    x = pair["p"].mean(1)
    left = np.flatnonzero(y[:, 0] & ~y[:, 1])
    right = np.flatnonzero(~y[:, 0] & y[:, 1])
    links = cKDTree(x[left]).sparse_distance_matrix(cKDTree(x[right]), 128, output_type="ndarray")
    keep = links["v"] >= 12
    l, r, d = left[links["i"][keep]], right[links["j"][keep]], links["v"][keep]
    busy = np.zeros(len(y), bool)
    match = []
    for j in np.lexsort((r, l, d)):
        a, b = l[j], r[j]
        if busy[a] or busy[b]:
            continue
        busy[a] = busy[b] = True
        match.append((a, b))
    return np.asarray(match, dtype="i8").reshape(-1, 2)


def switch_stats(pair, s):
    a, b = reversals(pair).T
    if not len(a):
        return dict(pairs=0)
    # A and B have opposite labels. D is positive when the first sheet scores higher.
    d = s[:, 0].astype(float) - s[:, 1]

    def win(x):
        return (x > 0).astype(float) + 0.5 * (x == 0)

    return dict(
        pairs=len(a),
        both_strict=float(((d[a] > 0) & (d[b] < 0)).mean()),
        endpoint_choice=float((win(d[a]) + win(-d[b])).mean() / 2),
        contrast_order=float(win(d[a] - d[b]).mean()),
    )


def inventory(pair):
    y = pair["y"]

    def count(f):
        return np.bincount(y[f, 0].astype(int) * 2 + y[f, 1], minlength=4).tolist()

    d = pair["distance"]
    groups = pair["rc"][:, :2] // 512
    return dict(
        columns=len(y),
        switches=len(reversals(pair)),
        order=["00", "01", "10", "11"],
        classes=count(np.ones(len(y), bool)),
        by_distance={
            f"{a}-{b}": count((d >= a) & (d < b)) for a, b in [(10, 20), (20, 26), (26, 32)]
        },
        by_tile={
            f"{r * 512},{c * 512}": count((groups == [r, c]).all(1))
            for r, c in np.unique(groups, axis=0)
        },
    )


def queries(pair):
    offsets = np.linspace(-28, 28, 7) / 8.64
    return (
        pair["p"][:, :, None, :] + pair["n"][:, :, None, :] * offsets[None, None, :, None]
    ).reshape(-1, 3)


def report(pair, scores):
    """The two sides use the same calibration. Only labelled pairs enter."""
    y = pair["y"]
    if scores.shape != (len(y), 2, 7) or not np.isfinite(scores).all():
        raise ValueError("Expected finite scores at all seven depths on both sides")
    mismatch = y[:, 0] != y[:, 1]
    d = pair["distance"]
    groups = pair["rc"][:, :2] // 512

    def score(s):
        def rate(f):
            v = f & mismatch
            votes = (s[v, 0] > s[v, 1]).astype(float) + 0.5 * (s[v, 0] == s[v, 1])
            truth = y[v, 0]
            a = float(votes[truth].mean()) if truth.any() else None
            b = float(1 - votes[~truth].mean()) if (~truth).any() else None
            both = (a + b) / 2 if a is not None and b is not None else None
            raw = float(np.where(truth, votes, 1 - votes).mean()) if len(truth) else None
            return dict(w058=a, w060=b, balanced=both, pooled=raw)

        all_pairs = rate(np.ones(len(y), bool))
        s0 = s[mismatch]
        actual = y[mismatch]
        pos, neg = s0[actual], s0[~actual]
        target = 0.8 * len(pos)
        cutoff = np.sort(pos)[-int(np.ceil(target))]
        w = (target - (pos > cutoff).sum()) / (pos == cutoff).sum()
        fa = float(((neg > cutoff) + w * (neg == cutoff)).mean())
        return dict(
            all=all_pairs,
            blank_hit80=fa,
            switches=switch_stats(pair, s),
            by_distance={
                f"{a}-{b}": rate((d >= a) & (d < b)) for a, b in [(10, 20), (20, 26), (26, 32)]
            },
            by_tile={
                f"{r * 512},{c * 512}": rate((groups == [r, c]).all(1))
                for r, c in np.unique(groups, axis=0)
            },
        )

    return dict(point=score(scores[:, :, 3]), band=score(scores.max(-1)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--offline", type=Path)
    inputs.add_argument("--fetch", type=Path)
    parser.add_argument("--weights", type=Path, help="If omitted, list the label counts only")
    args = parser.parse_args()
    cache = args.fetch or args.offline
    online = bool(args.fetch)
    root = cache / "benchmark1447"
    pin(root, online)
    data = columns(root)
    result = inventory(data)
    if args.weights:
        from .disk_ct import volume
        from .ink_argus import reader

        ct = volume("PHerc1447", "20250521151220", cache, online)
        line = np.array(json.loads((root / "umbilicus.json").read_bytes())["points_zyx"])

        def progress(i, total):
            if i % 10 == 0 or i == total:
                print(f"{i}/{total}", file=sys.stderr, flush=True)

        s, detail = evaluate(
            ct, line, reader(args.weights, fetch=online), queries(data), progress=progress
        )
        result["inference"] = detail
        result.update(report(data, s.reshape(-1, 2, 7)))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
