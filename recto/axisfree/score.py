"""Compare surfaces with a series of reference windings.

A piece is a connected part of a surface; pieces are compared, not files, because tools split their files
differently. Every piece gets one winding offset, the best one, and from there on it must follow its own turns.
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


def describe(reference, near=40.0):
    """Normal of every vertex in z, y, x, toward the next higher winding, and its distance to other windings.

    The distance is measured along the normal, because the vertices of a coarse reference can be far apart
    on sheets that touch.
    """
    point, winding = reference[:, 2::-1].astype(float), reference[:, 3].astype(int)
    trees = {k: (np.flatnonzero(winding == k), cKDTree(point[winding == k])) for k in np.unique(winding)}
    normal, gap = np.zeros_like(point), np.full(len(point), np.inf)
    for k, (rows, tree) in trees.items():
        p = point[rows]
        d, i = tree.query(p, range(1, min(9, len(p)) + 1))
        spacing = np.median(d[:, 1]) if len(p) > 1 else 0.0
        around = p[i] - p[i].mean(1, keepdims=True)
        n = np.linalg.eigh(np.einsum("nki,nkj->nij", around, around))[1][:, :, 0]
        toward = np.zeros(len(p))
        for other, (there, tree2) in trees.items():
            if other == k:
                continue
            d, j = tree2.query(p, distance_upper_bound=near)
            seen = np.flatnonzero(np.isfinite(d))
            step = point[there[j[seen]]] - p[seen]
            across = (step * n[seen]).sum(1)
            beside = np.sqrt(np.maximum(d[seen] ** 2 - across**2, 0))
            real = np.where(beside <= max(spacing, 1), abs(across), d[seen])
            gap[rows[seen]] = np.minimum(gap[rows[seen]], real)
            toward[seen] += np.sign(across) * np.sign(other - k) / d[seen].clip(1)
        n *= np.where(toward < 0, -1, 1)[:, None]
        same = np.einsum("ni,nki->nk", n, n[i]).sum(1)  # follow the neighbours where the sheets cross
        normal[rows] = n * np.where(same < 0, -1, 1)[:, None]
    return normal, gap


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


def _pieces(corner, index):
    """Connected piece, normal, and direction of the normal in turns about z, followed from cell to cell."""
    normal = np.cross(corner[:, 3] - corner[:, 0], corner[:, 2] - corner[:, 1])
    angle = np.arctan2(normal[:, 1], normal[:, 2])
    pairs = [(index[1:], index[:-1]), (index[:, 1:], index[:, :-1])]
    u, v = (np.concatenate([p[k][(p[0] >= 0) & (p[1] >= 0)] for p in pairs]) for k in (0, 1))
    graph = coo_matrix((np.ones(len(u)), (u, v)), (len(angle), len(angle))).tocsr()
    piece = connected_components(graph, directed=False)[1]
    out = angle.copy()
    for start in np.unique(piece, return_index=True)[1]:
        order, before = breadth_first_order(graph, start, directed=False)
        for i in order[1:]:
            j = before[i]
            out[i] = out[j] + (angle[i] - angle[j] + np.pi) % (2 * np.pi) - np.pi
    return piece, normal, out / (2 * np.pi)


def match(folder, reference, normal, radius=4.0):
    """For every reference vertex the distance to the nearest TIFXYZ in a folder, its piece, and its turn there.
    The distance is infinite beyond `radius`. Turns are those of the side that looks to higher windings."""
    corner, piece, turn, facing, count = [], [], [], [], 0
    for path in sorted(Path(folder).glob("*.tifxyz")):
        ok, four = cells(read(path))
        four = np.stack(four, 1)
        index = np.full(ok.shape, -1)
        index[ok] = np.arange(len(four))
        part, n, t = _pieces(four, index)
        corner.append(four)
        piece.append(part + count)
        turn.append(t)
        facing.append(n)
        count += part.max(initial=-1) + 1
    corner, piece, turn, facing = map(np.concatenate, (corner, piece, turn, facing))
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
    hit = best <= radius
    side = np.zeros(count)
    np.add.at(side, piece[which[hit]], np.sign((facing[which[hit]] * normal[hit]).sum(1)))
    return np.where(hit, best, np.inf), piece[which], turn[which] + 0.5 * (side[piece[which]] < 0)


def seam(normal):
    """The direction in turns farthest from all normals of the reference: windings change number there."""
    angle = np.sort(np.arctan2(normal[:, 1], normal[:, 2]) / (2 * np.pi) % 1)
    gap = np.diff(np.r_[angle, angle[0] + 1])
    return angle[gap.argmax()] + gap.max() / 2


def score(distance, piece, turn, winding, spiral=0, cut=0.0):
    """Scores as shares of the reference vertices.

    within2, within4   distance to the nearest surface, whatever its winding
    right              within 4 voxels, on a piece that is on the right winding there
    wrong              share of the vertices within 4 voxels that are not right; small pieces make it small
    largest            right vertices of the largest piece of every winding
    joined             chance that two vertices of one winding are right and on one piece

    A piece that makes a full turn moves by `spiral` windings, +1 or -1, when its normal passes the direction
    `cut`. With 0 every piece belongs to a single winding.
    """
    n, hit = len(distance), np.isfinite(distance)
    w, s = winding[hit].astype(int), piece[hit]
    offset = w - (spiral * np.floor(turn[hit] - cut)).astype(int)
    pair, which, size = np.unique(np.c_[s, offset], axis=0, return_inverse=True, return_counts=True)
    order = np.lexsort((-size, pair[:, 0]))
    chosen = order[np.unique(pair[order, 0], return_index=True)[1]]
    right = np.isin(which.ravel(), chosen)
    held, count = np.unique(np.c_[w, s][right], axis=0, return_counts=True)
    total = dict(zip(*np.unique(winding.astype(int), return_counts=True)))
    largest = sum(count[held[:, 0] == k].max(initial=0) for k in total)
    pairs = sum(float((count[held[:, 0] == k].astype(float) ** 2).sum()) for k in total)
    return {
        "within2": float((distance <= 2).sum() / n),
        "within4": float((distance <= 4).sum() / n),
        "right": float(right.sum() / n),
        "wrong": float(1 - right.sum() / max(hit.sum(), 1)),
        "largest": float(largest / n),
        "joined": float(pairs / sum(float(k) ** 2 for k in total.values())),
    }


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("surfaces", nargs="+", help="folders with .tifxyz surfaces, one per tool")
    a.add_argument("--reference", required=True, help=".npy with x, y, z, winding")
    a.add_argument("--clear", type=float, default=6.0, help="also score vertices this far from other windings")
    a.add_argument("--spiral", type=int, default=0, help="+1 or -1 if the reference has whole turns")
    a = a.parse_args()
    reference = np.load(a.reference)
    normal, gap = describe(reference)
    for folder in a.surfaces:
        found = match(folder, reference, normal)
        for name, keep in (("all", gap >= 0), ("clear", gap >= a.clear)):
            result = score(*(x[keep] for x in found), reference[keep, 3], a.spiral, seam(normal))
            print(folder, name, int(keep.sum()), json.dumps({k: round(v, 3) for k, v in result.items()}))


if __name__ == "__main__":
    main()
