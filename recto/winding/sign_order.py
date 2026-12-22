# SPDX-License-Identifier: MIT
"""Rank proposed sign orders on a line without individual box coordinates."""
from itertools import permutations
import numpy as np


def transition(columns, dy):
    """Row-stochastic prior over advances, truncated only at image boundaries."""
    columns = np.asarray(columns, dtype=float)
    dy = np.asarray(dy, dtype=float)
    x, y = np.meshgrid(columns, dy, indexing="ij")
    x = x.ravel()
    y = y.ravel()
    delta = x[None, :] - x[:, None]
    col = np.exp(-0.5 * ((delta - 352) / 112) ** 2) + 0.18 * np.exp(-0.5 * ((delta - 680) / 135) ** 2)
    col *= (delta >= 192) & (delta <= 832)
    row = np.exp(-0.5 * ((y[None, :] - y[:, None]) / 56) ** 2)
    # Normalize row motion, retain the lost mass at the right image boundary.
    each = np.exp(-0.5 * ((dy[None, :] - dy[:, None]) / 56) ** 2).sum(1)
    row /= np.tile(each, len(columns))[:, None]
    return (col * row) / max(float(col[0, :: len(dy)].sum()), 1.0e-30)


def scores(logp, orders, columns, dy, chunk=512):
    """Sum over all allowed paths. Inputs have shape (column, row, class)."""
    values = np.asarray(logp, dtype=float)
    ids = np.asarray(orders, dtype=int)
    if values.shape[:2] != (len(columns), len(dy)) or values.ndim != 3:
        raise ValueError("Check window dimensions")
    if ids.ndim != 2 or ids.shape[1] == 0 or np.min(ids) < 0 or np.max(ids) >= values.shape[2]:
        raise ValueError("Check order matrix")
    if not np.isfinite(values).all():
        raise ValueError("Missing or non-finite score")
    p = (np.exp(values.reshape(-1, values.shape[2]).T) + 1 / 240) ** 0.75
    t = transition(columns, dy)
    y = []
    for i in range(0, len(ids), chunk):
        part = ids[i : i + chunk]
        a = p[part[:, 0]] / t.shape[0]
        for j in range(1, part.shape[1]):
            a = (a @ t) * p[part[:, j]]
        v = a.sum(1)
        if not (v > 0).all():
            raise ValueError("No complete placement")
        y.append(np.log(v))
    return np.concatenate(y)


def enumeration(logp, sequence, columns, dy):
    """Exhaustive comparison, intended only for short phrases."""
    seq = tuple(map(int, sequence))
    if len(seq) > 8:
        raise ValueError("Limit enumeration to eight signs")
    ordered = sorted(set(permutations(seq)))
    ll = scores(logp, ordered, columns, dy)
    margin = ll - ll[ordered.index(seq)]
    return margin


def count(margin):
    # Count numerical ties against the proposed order.
    return dict(
        n=len(margin),
        rank=int(np.sum(margin >= -1.0e-9)),
        fraction=float(np.mean(margin >= -1.0e-9)),
        ties=int(np.sum(abs(margin) <= 1.0e-9)),
        log_gap_to_best=float(np.max(margin)),
    )


def combined(left, right):
    # Exact upper tail of the sum of two independent permutation scores.
    rhs = np.sort(np.asarray(right, dtype=float))
    ranks = len(rhs) - np.searchsorted(rhs, -np.asarray(left) - 1.0e-9, side="left")
    n = len(left) * len(right)
    return dict(n=n, rank=int(ranks.sum()), fraction=float(ranks.sum() / n))


def check():
    cols = np.arange(51) * 64 + 288
    dy = np.array([-56, 0, 56])
    s = [0, 1, 1, 2]
    uniform = np.full((51, 3, 24), -np.log(24.0))
    flat = enumeration(uniform, s, cols, dy)
    assert len(flat) == 12 and count(flat)["fraction"] == 1.0
    assert combined(flat, flat)["fraction"] == 1.0
    v = np.full((51, 3, 24), -9.0)
    for j, k in enumerate(s):
        v[3 + 5 * j, :, k] = 0
    m = enumeration(v, s, cols, dy)
    assert count(m)["rank"] == 1
    assert combined(m, m)["rank"] == 1
    rng = np.random.default_rng(42)
    a, b = rng.normal(size=7), rng.normal(size=9)
    assert combined(a, b)["rank"] == int(np.sum(a[:, None] + b >= -1.0e-9))


if __name__ == "__main__":
    check()
    print("Order tests passed")
