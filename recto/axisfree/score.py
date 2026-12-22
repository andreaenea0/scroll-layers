"""Compare surfaces with a series of reference windings.

Every surface gets one winding offset, chosen once; from there on it must follow its own turns.
Vertices are x, y, z, winding.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.spatial import cKDTree

from .tifxyz import cells, read


def nearest_winding(reference):
    """Distance from every vertex to the closest other winding: small where the reference is ambiguous."""
    out = np.full(len(reference), np.inf)
    w = reference[:, 3]
    trees = {k: cKDTree(reference[w == k, :3]) for k in np.unique(w)}
    for k in trees:
        for other in (k - 1, k + 1):
            if other in trees:
                d, _ = trees[other].query(reference[w == k, :3])
                out[w == k] = np.minimum(out[w == k], d)
    return out


def _to_segment(p, a, b):
    along = np.clip(((p - a) * (b - a)).sum(1) / np.maximum(((b - a) ** 2).sum(1), 1e-12), 0, 1)
    return np.linalg.norm(p - a - along[:, None] * (b - a), axis=1)


def _to_triangle(p, a, b, c):
    """Distance from points to triangles, row by row."""
    normal = np.cross(b - a, c - a)
    square = np.maximum((normal**2).sum(1), 1e-12)
    inside = np.ones(len(p), bool)
    for q, r in ((a, b), (b, c), (c, a)):
        inside &= (np.cross(r - q, p - q) * normal).sum(1) >= 0
    edges = np.min([_to_segment(p, q, r) for q, r in ((a, b), (b, c), (c, a))], 0)
    return np.where(inside, abs(((p - a) * normal).sum(1)) / np.sqrt(square), edges)


def _turns(corner, index):
    """Direction of the normal of every cell in turns about z, followed from cell to cell."""
    normal = np.cross(corner[:, 3] - corner[:, 0], corner[:, 2] - corner[:, 1])
    angle = np.arctan2(normal[:, 1], normal[:, 2])
    pairs = [(index[1:], index[:-1]), (index[:, 1:], index[:, :-1])]
    u, v = (np.concatenate([p[k][(p[0] >= 0) & (p[1] >= 0)] for p in pairs]) for k in (0, 1))
    graph = coo_matrix((np.ones(len(u)), (u, v)), (len(angle), len(angle))).tocsr()
    out = angle.copy()
    for start in np.unique(connected_components(graph, directed=False)[1], return_index=True)[1]:
        order, before = breadth_first_order(graph, start, directed=False)
        for i in order[1:]:
            j = before[i]
            out[i] = out[j] + (angle[i] - angle[j] + np.pi) % (2 * np.pi) - np.pi
    return out / (2 * np.pi)


def match(folder, reference, radius=4.0):
    """For every reference vertex the distance to the nearest TIFXYZ in a folder, its number, and its turn there.
    The distance is infinite beyond `radius`."""
    corner, sheet, turn = [], [], []
    for k, path in enumerate(sorted(Path(folder).glob("*.tifxyz"))):
        ok, four = cells(read(path))
        four = np.stack(four, 1)
        index = np.full(ok.shape, -1)
        index[ok] = np.arange(len(four))
        corner.append(four)
        sheet.append(np.full(len(four), k))
        turn.append(_turns(four, index))
    corner, sheet, turn = map(np.concatenate, (corner, sheet, turn))
    centre = corner.mean(1)
    size = np.linalg.norm(corner - centre[:, None], axis=2).max(1)
    wide = size > 4 * np.median(size)  # rare stretched cells would make the search slow
    best, which = np.full(len(reference), np.inf), np.zeros(len(reference), int)
    for group in (np.flatnonzero(~wide), np.flatnonzero(wide)):
        if not len(group):
            continue
        tree, reach = cKDTree(centre[group]), radius + size[group].max()
        for rows in np.array_split(np.arange(len(reference)), len(reference) // 20000 + 1):
            p = reference[rows][:, 2::-1]
            near = tree.query_ball_point(p, reach)
            v = np.repeat(np.arange(len(rows)), [len(x) for x in near])
            if not len(v):
                continue
            c = group[np.concatenate([np.array(x, int) for x in near])]
            a, b, e, f = corner[c].transpose(1, 0, 2)
            d = np.minimum(_to_triangle(p[v], a, b, e), _to_triangle(p[v], f, b, e))
            order = np.lexsort((d, v))
            first = order[np.unique(v[order], return_index=True)[1]]
            r, d, c = rows[v[first]], d[first], c[first]
            closer = d < best[r]
            best[r[closer]], which[r[closer]] = d[closer], c[closer]
    return np.where(best <= radius, best, np.inf), sheet[which], turn[which]


def _mismatches(winding, turn, options):
    """Matches of one surface outside its best winding, for every way to number the turns."""
    out = []
    for sign, phase in options:
        # the grid may face either side of the papyrus, which moves the angle by half a turn
        flips = [winding - (np.floor(sign * turn + phase + f)).astype(int) for f in ((0, 0.5) if sign else (0,))]
        out.append(len(winding) - max(np.unique(w, return_counts=True)[1].max() for w in flips))
    return np.array(out)


def score(distance, sheet, turn, winding):
    """Shares of the reference within 2 and 4 voxels, share of matches on the wrong winding,
    and share of each winding covered by its largest single surface.

    `turn` is the direction of the normal in turns, followed along the surface. The reference starts a new
    winding at one direction, the same for all surfaces, or never in a flat stack.
    """
    n, hit = len(distance), np.isfinite(distance)
    w, s, t = winding[hit].astype(int), sheet[hit], turn[hit]
    options = [(0, 0)] + [(sign, phase) for sign in (-1, 1) for phase in np.arange(16) / 16]
    order = np.argsort(s, kind="stable")
    parts = np.split(order, np.flatnonzero(np.diff(s[order])) + 1) if len(s) else []
    wrong = np.sum([_mismatches(w[p], t[p], options) for p in parts], 0).min() if parts else 0
    largest = sum(np.unique(s[w == k], return_counts=True)[1].max() for k in np.unique(w))
    return {
        "within2": float((distance <= 2).sum() / n),
        "within4": float((distance <= 4).sum() / n),
        "wrong": float(wrong / max(hit.sum(), 1)),
        "largest": float(largest / n),
    }


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("surfaces", help="folder with .tifxyz surfaces")
    a.add_argument("reference", help=".npy with x, y, z, winding")
    a.add_argument("--clear", type=float, default=6.0, help="also score vertices this far from other windings")
    a = a.parse_args()
    reference = np.load(a.reference)
    found, gap = match(a.surfaces, reference), nearest_winding(reference)
    for name, keep in (("all", gap >= 0), ("clear", gap >= a.clear)):
        result = score(*(x[keep] for x in found), reference[keep, 3])
        print(name, int(keep.sum()), json.dumps({k: round(v, 3) for k, v in result.items()}))


if __name__ == "__main__":
    main()
