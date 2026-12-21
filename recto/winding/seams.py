"""Join consecutive height blocks only along complete strips with matching depths."""

import json

import numpy as np

from .polar import quads
from .sweep import WIDTH, read
from .unroll import area_cosine

STEP = 192


def records(root, z):
    return json.loads((root / f"slab{z:05d}.json").read_text())["items"]


def part(root, z, i, meta):
    return read(root / f"z{z:05d}" / f"{i:04d}.blosc", meta)


def rim(root, z):
    table = records(root, z)
    top = {}
    bottom = {}
    for i, rec in enumerate(table):
        front = rec["row"] == 0
        back = rec["row"] + rec["shape"][0] == STEP // 2
        if not (front or back):
            continue
        x = part(root, z, i, rec)
        if front:
            top[i] = (int(rec["start"]), x[:2].copy())
        if back:
            bottom[i] = (int(rec["start"]), x[-2:].copy())
    return top, bottom


def rows(side, idx):
    # Every interval considered must be attached to a complete cell.
    lines = []
    for i, (start, g) in side.items():
        j = np.flatnonzero(quads(g > 0)[0])
        if len(j):
            t = start + j
            a, b = g[idx, j], g[idx, j + 1]
            code = (t % WIDTH) * 32768 + a + b
            lines.append(np.column_stack([code, np.full(len(t), i), t, a, b]))
    return np.vstack(lines) if lines else np.empty((0, 5), int)


def votes(u, v):
    a = rows(u, -1)
    b = rows(v, 0)
    if not len(a) or not len(b):
        return []
    b = b[np.argsort(b[:, 0])]
    where = np.searchsorted(b[:, 0], a[:, 0])
    out = []
    for j in [where - 1, where]:
        t = b[j.clip(0, len(b) - 1)]
        keep = (
            (abs(t[:, 0] - a[:, 0]) <= 8)
            & (abs(t[:, 3] - a[:, 3]) <= 4)
            & (abs(t[:, 4] - a[:, 4]) <= 4)
        )
        aligned = a[keep, 2] - t[keep, 2]
        if (aligned % WIDTH).any():
            raise ValueError("Check ray numbering")
        out.append(np.column_stack([a[keep, 1], t[keep, 1], aligned]))
    keys, n = np.unique(np.vstack(out), axis=0, return_counts=True)
    return [(int(n[i]), *map(int, keys[i])) for i in np.argsort(-n, kind="stable") if n[i] >= 8]


def longest(v):
    edge = np.flatnonzero(np.diff(np.r_[False, v, False])).reshape(-1, 2)
    if not len(edge):
        return 0, None
    width = edge[:, 1] - edge[:, 0]
    return int(width.max()), int(edge[width.argmax(), 0])


def overlap(u, v, shift):
    c1, x = u
    c2, y = v
    c2 += shift
    first = max(c1, c2)
    last = min(c1 + x.shape[1], c2 + y.shape[1])
    if last <= first:
        return first, None, None
    return first, x[:, first - c1 : last - c1], y[:, first - c2 : last - c2]


def seam(u, v, shift):
    first, g, h = overlap(u, v, shift)
    if g is None:
        return None
    d = np.vstack([g[-1], h[0]])
    live = (d > 0).all(0)
    gap = abs(d[0] - d[1])
    area, cosine = area_cosine(d)
    faces = quads(d > 0)[0]
    good = live & (gap <= 4)
    connect = quads(g > 0)[0] & quads(h > 0)[0] & good[:-1] & good[1:] & (cosine[0] >= 0.1)
    length, left = longest(connect)
    if not length:
        return None
    return dict(
        pairs=int(live.sum()),
        jumps=int((live & ~good).sum()),
        folds=int((faces & (cosine[0] < 0.1)).sum()),
        cells=int(faces.sum()),
        bridges=int(connect.sum()),
        run=length,
        start=first + left,
        area=float(area[0, faces].sum(dtype="f8") * 0.0009362**2),
    )


def candidates(u, v):
    result = []
    for count, i, j, shift in votes(u, v):
        rec = seam(u[i], v[j], shift)
        if rec is not None:
            result.append(dict(above=i, below=j, offset=shift, **rec))
    return result


def eligible(t, tolerance=0.01, min_run=12, min_support=32):
    return (
        t["bridges"] >= min_support
        and t["run"] >= min_run
        and t["jumps"] + t["folds"] <= tolerance * t["pairs"]
    )


def index(root, zs):
    return {(z, i): meta for z in zs for i, meta in enumerate(records(root, z))}


def edges(root, zs):
    lines = []
    last = None
    previous = {}
    for z in zs:
        top, bottom = rim(root, z)
        if last is not None and z - STEP == last:
            for t in candidates(previous, top):
                lines.append(dict(z=last, **t))
        last = z
        previous = bottom
    return lines


from functools import lru_cache


def join(root, book, lines, tolerance=0.01, limit=None):
    """Align adjacent patches on a common turn index. Every overlap in a block must keep radial order."""
    parent = {k: k for k in book}
    paths = {k: [(k[0], k[1], 0)] for k in book}
    origins = {k: 0 for k in book}
    walls = {k: {k[0]: [(k[1], 0)]} for k in book}
    boxes = {k: (r["start"], r["start"] + r["shape"][1]) for k, r in book.items()}
    stats = dict(eligible=0, cycle=0, cycle_error=0, conflict=0, width=0, joined=0)

    @lru_cache(maxsize=144)
    def grid(z, k):
        return part(root, z, k, book[z, k])

    @lru_cache(maxsize=400000)
    def compatible(z, i, j, delta):
        a, b = book[z, i], book[z, j]
        y0 = max(a["row"], b["row"])
        y1 = min(a["row"] + a["shape"][0], b["row"] + b["shape"][0])
        if y1 <= y0:
            return True
        c1 = a["start"]
        e1 = c1 + a["shape"][1]
        c2 = b["start"] + delta
        e2 = c2 + b["shape"][1]
        periods = range((c2 - e1) // WIDTH + 1, (e2 - c1 - 1) // WIDTH + 1)
        if not len(periods):
            return True
        x = grid(z, i)[y0 - a["row"] : y1 - a["row"]]
        y = grid(z, j)[y0 - b["row"] : y1 - b["row"]]
        for k in periods:
            d = k * WIDTH
            first = max(c1, c2 - d)
            last = min(e1, e2 - d)
            if last <= first:
                continue
            u = x[:, first - c1 : last - c1]
            v = y[:, first + d - c2 : last + d - c2]
            both = (u > 0) & (v > 0)
            if not both.any():
                continue
            if (
                k == 0
                or (k > 0 and ((u - v < 12 * k) & both).any())
                or (k < 0 and ((v - u < -12 * k) & both).any())
            ):
                return False
        return True

    def fits(a, b, shift):
        for z, group in walls[b].items():
            for j, d in group:
                for i, c in walls[a].get(z, []):
                    if not compatible(z, i, j, d + shift - c):
                        return False
        return True

    chosen = []
    for t in sorted(lines, key=lambda a: -(a["bridges"] + a["run"])):
        if not eligible(t, tolerance):
            continue
        stats["eligible"] += 1
        left, right = (t["z"], t["above"]), (t["z"] + STEP, t["below"])
        a, b = parent[left], parent[right]
        shift = t["offset"] + origins[left] - origins[right]
        if a == b:
            stats["cycle" if shift == 0 else "cycle_error"] += 1
            continue
        if len(paths[a]) < len(paths[b]):
            a, b = b, a
            shift = -shift
        low = min(boxes[a][0], boxes[b][0] + shift)
        high = max(boxes[a][1], boxes[b][1] + shift)
        if limit is not None and high - low > limit:
            stats["width"] += 1
            continue
        if not fits(a, b, shift):
            stats["conflict"] += 1
            continue
        boxes[a] = low, high
        for z, k, d in paths.pop(b):
            parent[z, k] = a
            origins[z, k] = d + shift
            paths[a].append((z, k, d + shift))
            walls[a].setdefault(z, []).append((k, d + shift))
        del walls[b], boxes[b]
        chosen.append(t)
        stats["joined"] += 1
    grid.cache_clear()
    return [sorted(p) for p in paths.values()], stats, chosen
