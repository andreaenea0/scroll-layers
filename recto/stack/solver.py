"""Track three ordered sheets along rays meeting both supplied grids."""

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d

from recto.winding.solver import grid, make, peaks_along_ray, prune, smooth

BINS = 16
GAP = 4


def count_peaks(f):
    """Count qualifying interior peaks. The denominator includes short rays."""
    t = f["span"][f["active"]].astype(float)
    if not len(t):
        return np.empty(0, dtype=np.int32)
    y, _, peak = peaks_along_ray(f["signal"], t)
    x = f["steps"][None, :]
    left = np.minimum.accumulate(np.where(x >= 0, y, 255.0), axis=1)
    right = np.minimum.accumulate(np.where(x <= t[:, None], y, 255.0)[:, ::-1], axis=1)
    separated = peak & ((y - np.maximum(left, right[:, ::-1])) > 50)
    return separated.sum(axis=1)


def response(f):
    """Map all profiles to the same 65 relative positions between the flanks."""
    active = f["active"]
    t = f["span"][active].astype(np.float32)
    y = gaussian_filter1d(f["signal"], 0.85, axis=1, mode="nearest")
    x = f["steps"][None, :].astype(np.float32)
    left = np.minimum.accumulate(np.where(x >= 0, y, np.float32(255.0)), axis=1)
    right = np.minimum.accumulate(np.where(x <= t[:, None], y, np.float32(255.0))[:, ::-1], axis=1)
    strength = y - 0.38 * np.maximum(left, right[:, ::-1])
    fractions = np.linspace(0, 1, GAP * BINS + 1, dtype=np.float32)
    z = t[:, None] * fractions[None, :]
    row = np.arange(len(t), dtype=np.int32)[:, None]
    j = np.floor(z).astype(np.int32) + 6
    w = (z + 6 - j).astype(np.float32)
    score = (1 - w) * strength[row, j] + w * strength[row, j + 1]
    clearance = np.minimum(z, t[:, None] - z)
    score *= np.clip((clearance - 2) / 3, 0, 1)
    s = gaussian_filter(grid(active, score), (1, 1, 0.82), mode="nearest")[active]
    mass = gaussian_filter(active.astype(np.float32), 1.0, mode="nearest")[active]
    score *= 0.90
    score += 0.10 * s / np.maximum(mass[:, None], 0.01)
    return score, t


def ordered_path(score, t):
    """Resolve collisions by maximizing the score of one entire ordered path."""
    length = score.shape[1]
    missing = np.float32(-1e6)
    u = np.arange(length, dtype=np.float32) / BINS
    dz = t[:, None] / (GAP * BINS)
    best = np.full_like(score, missing)
    best[:, 0] = 0
    links = []
    for k in range(1, GAP):
        lo = max(1, int((k - 1.10) * BINS))
        hi = min(length - 1, int((k + 1.10) * BINS) + 1)
        vals = np.full_like(score, missing)
        parent = np.zeros(score.shape, np.int16)
        for step in range(int(0.20 * BINS), int(2.2 * BINS) + 1):
            j = max(lo, step)
            if j >= hi:
                continue
            val = best[:, j - step : hi - step] - 62 * (step / BINS - 1.0) ** 2
            take = (val > vals[:, j:hi]) & (step * dz >= 4.2)
            np.copyto(parent[:, j:hi], np.int16(step), where=take)
            np.copyto(vals[:, j:hi], val, where=take)
        best = vals + score - 72 * (u[None, :] - k) ** 2
        links.append(parent)
    best -= 62 * (GAP - u[None, :] - 1.0) ** 2
    best[dz * (length - 1 - np.arange(length)) < 4.2] = missing
    index = np.argmax(best, axis=1)
    rows = np.arange(len(t))
    possible = best[rows, index] > -1e4
    depth = []
    for parent in links[::-1]:
        z = index.clip(1, length - 2)
        a, b, c = (score[rows, z + r] for r in [-1, 0, 1])
        sub = np.where((b > a) & (b > c), 0.5 * (c - a) / np.maximum(0.05, 2 * b - a - c), 0)
        q = (z + sub) * dz[:, 0] + 0.4
        depth.append(q.astype(np.float32))
        index -= parent[rows, index]
    return np.array(depth[::-1]), possible


def normalize(a):
    return a / np.maximum(1e-22, a.sum(axis=1, keepdims=True))


def marginals(likelihoods, transition):
    """Sum over compatible locations for the other two layers, given both flanks."""
    history = []
    for i, current in enumerate(likelihoods):
        incoming = history[-1] @ transition if i else transition[0:1, :]
        history.append(normalize(current * incoming))
    after = transition[:, -1][None, :]
    for j in range(len(history) - 1, -1, -1):
        history[j] = normalize(history[j] * after)
        if j:
            after = normalize((after * likelihoods[j]) @ transition.T)
    return history


def infer(f):
    active = f["active"]
    score, t = response(f)
    units = np.arange(score.shape[1], dtype=np.float32) / BINS
    dz = t[:, None] / GAP
    step = units[None, :] - units[:, None]
    cost = ((step - 1) / 0.8) ** 2 + (0.18 / np.maximum(step, 0.01)) ** 4
    trans = (np.exp(-0.5 * cost) * (step >= 0.25)).astype(np.float32)
    ranks = np.arange(1, GAP, dtype=np.float32)
    offset = np.abs(units[None, :] - ranks[:, None])
    loc = np.exp(-0.5 * (offset / 0.92) ** 2)
    likelihood = np.exp((score - score.max(axis=1, keepdims=True)) / 16)
    likelihood[(dz * units[None, :] < 3.8) | (dz * (GAP - units)[None, :] < 3.8)] = 0
    local = [likelihood * w[None, :] for w in loc]
    beliefs = marginals(local, trans)
    # Pool the probabilities of corresponding ranks across nearby profiles.
    for _ in range(5):
        updated = []
        for i, b in enumerate(beliefs):
            field = grid(active, b)
            evidence = gaussian_filter(field, (1.35, 1.35, BINS * 0.17), mode="nearest")[active]
            prob = evidence / np.maximum(evidence.max(axis=1, keepdims=True), 1e-9)
            prior = (0.05 + 0.95 * prob) ** 1.3
            updated.append(local[i] * prior)
        beliefs = marginals(updated, trans)

    # Refine the mode within its own peak. Ordered marginal modes can still
    # collide when there are two very different plausible sequences.
    depths = []
    for i, b in enumerate(beliefs):
        mode = gaussian_filter1d(b, 1.3, axis=1, mode="constant").argmax(axis=1)
        diff = mode[:, None] - np.arange(b.shape[1], dtype=np.float32)[None, :]
        w = b * np.exp(-0.5 * (diff / (BINS * 0.17)) ** 2).astype(np.float32)
        d = (normalize(w) @ units) * dz[:, 0] + 0.4
        depths.append(np.where(w.sum(axis=1) > 0, d, (i + 1) * dz[:, 0]))
    depths = np.array(depths)
    gaps = np.diff(np.vstack([np.zeros((1, len(t))), depths, t]), axis=0)
    conflict = (gaps < 4.2).any(axis=0)
    valid = t >= 16
    if conflict.any():
        path, possible = ordered_path(score[conflict], t[conflict])
        depths[:, conflict] = path
        valid[conflict] &= possible
    return depths, valid, int(conflict.sum())


def surfaces(f):
    """Produce provisional sheets 1, 2 and 3. Only complete faces are usable."""
    active = f["active"]
    if not active.any():
        return [np.full_like(f["Q"], -1.0) for _ in range(3)], 0
    depth, valid, conflicts = infer(f)
    mask = grid(active, valid)
    t = f["span"][active]
    layers = []
    for z in depth:
        z = np.where(valid, z, 0)
        fraction = grid(active, z / t)
        delta = (smooth(fraction, mask, 0.85)[active] - z / t) * t
        layers.append(z + 0.08 * np.clip(delta, -7, 7))
    stack = np.vstack([np.zeros((1, len(t))), *layers, t])
    keep = valid & (np.min(np.diff(stack, axis=0), axis=0) >= 3)
    use = grid(active, keep)
    return [prune(make(f, grid(active, z), use), f["Q"]) for z in layers], conflicts
