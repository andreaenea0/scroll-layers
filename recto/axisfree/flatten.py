"""Unroll one sheet of oriented patches into the plane and sample it on a regular grid."""

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay, cKDTree


def _system(n, u, v, w):
    lap = coo_matrix((np.r_[w, w, -w, -w], (np.r_[u, v, u, v], np.r_[u, v, v, u])), (n, n))
    return splu((lap + diags(np.r_[1.0, np.full(n - 1, 1e-9)])).tocsc())


def _divergence(n, u, v, flow):
    return np.stack([np.bincount(v, f, n) - np.bincount(u, f, n) for f in flow.T], 1)


def smooth(point, normal, u, v, w, rounds=3, rate=0.6):
    """Move points along their normals to agree with their neighbours. A circular arc stays where it is."""
    n, total = len(point), np.bincount(u, w, len(point)) + np.bincount(v, w, len(point)) + 1e-9
    for _ in range(rounds):
        lift = w * ((point[v] - point[u]) * (normal[u] + normal[v])).sum(1) / 2
        point = point + (rate * (np.bincount(u, lift, n) - np.bincount(v, lift, n)) / total)[:, None] * normal
    return point


def unroll(point, normal, u, v, w, rounds=5):
    """Isometric chart by least squares on the links.

    Returns the chart position of every patch (first axis along the scroll), the two chart axes
    as 3D directions at every patch, and the relative stretch of every link.
    """
    n = len(point)
    up = np.zeros_like(point)
    up[:, 0] = 1
    up[abs(normal[:, 0]) > 0.97] = [0, 1, 0]
    e1 = up - (up * normal).sum(1)[:, None] * normal
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(normal, e1)

    # Angle between the vertical at u, carried along the sheet to v, and the vertical at v.
    axis, dot = np.cross(normal[u], normal[v]), (normal[u] * normal[v]).sum(1)
    carried = e1[u] * dot[:, None] + np.cross(axis, e1[u])
    carried += axis * ((axis * e1[u]).sum(1) / (1 + np.maximum(dot, -0.9)))[:, None]
    bend = np.arctan2((carried * e2[v]).sum(1), (carried * e1[v]).sum(1))
    solver = _system(n, u, v, w)
    angle = solver.solve(_divergence(n, u, v, (-w * bend * (abs(bend) < 1))[:, None]))[:, 0]

    step = point[v] - point[u]
    length = np.linalg.norm(step, axis=1)

    def local(i):
        x = np.c_[(step * e1[i]).sum(1), (step * e2[i]).sum(1)]
        return x * (length / np.maximum(np.linalg.norm(x, axis=1), 1e-6))[:, None]

    def rotate(x, t):
        c, s = np.cos(t), np.sin(t)
        return np.c_[c * x[:, 0] - s * x[:, 1], s * x[:, 0] + c * x[:, 1]]

    ends = ((u, local(u)), (v, local(v)))
    for k in range(rounds + 1):
        flow = sum(rotate(x, angle[i]) for i, x in ends) / 2
        chart = solver.solve(_divergence(n, u, v, w[:, None] * flow))
        if k == rounds:
            break
        d = chart[v] - chart[u]
        c = sum(np.bincount(i, w * (x * d).sum(1), n) for i, x in ends)
        s = sum(np.bincount(i, w * (x[:, 0] * d[:, 1] - x[:, 1] * d[:, 0]), n) for i, x in ends)
        angle = np.arctan2(s, c)
    c, s = np.cos(angle)[:, None], np.sin(angle)[:, None]
    stretch = abs(np.linalg.norm(chart[v] - chart[u], axis=1) / length - 1)
    return chart, np.stack([c * e1 - s * e2, s * e1 + c * e2], 1), stretch


def sample(point, chart, axes, quality, step=20.0, hole=60.0, rim=20.0):
    """Grid of points in z, y, x and of quality; NaN where the sheet has no patch near.

    Inside the sheet the grid interpolates between patches, skipping triangles with a side longer
    than `hole` or much longer in space than in the chart. Up to `rim` voxels past the last patch
    it follows the tangent plane, so that border cells are not lost.
    """
    mesh = Delaunay(chart)
    tri = mesh.simplices
    good = np.ones(len(tri), bool)
    for a, b in ((0, 1), (1, 2), (2, 0)):
        flat = np.linalg.norm(chart[tri[:, a]] - chart[tri[:, b]], axis=1)
        space = np.linalg.norm(point[tri[:, a]] - point[tri[:, b]], axis=1)
        good &= (flat < hole) & (space < 1.4 * flat + 3)
    lo, hi = np.floor(chart.min(0) / step), np.ceil(chart.max(0) / step)
    nodes = np.stack(np.meshgrid(*(np.arange(a, b + 1) for a, b in zip(lo, hi)), indexing="ij"), -1) * step
    shape, nodes = nodes.shape[:2], nodes.reshape(-1, 2)
    out = np.full((len(nodes), 4), np.nan)
    where = mesh.find_simplex(nodes)
    ok = (where >= 0) & good[where]
    t = mesh.transform[where[ok]]
    bary = np.einsum("nij,nj->ni", t[:, :2], nodes[ok] - t[:, 2])
    bary = np.c_[bary, 1 - bary.sum(1)][:, :, None]
    values = np.c_[point, quality]
    out[ok] = (values[tri[where[ok]]] * bary).sum(1)
    rest = np.flatnonzero(~ok)
    d, j = cKDTree(chart).query(nodes[rest], distance_upper_bound=rim)
    near = np.isfinite(d)
    rest, j, d = rest[near], j[near], d[near]
    offset = nodes[rest] - chart[j]
    out[rest, :3] = point[j] + offset[:, :1] * axes[j, 0] + offset[:, 1:] * axes[j, 1]
    out[rest, 3] = quality[j] * (1 - d / (2 * rim))
    out = out.reshape(*shape, 4)
    return out[..., :3], out[..., 3]


def _crossings(row):
    """Pairs of segments of one polyline (n x 2, NaN breaks it) that cross, neighbours aside."""
    first = np.flatnonzero(np.isfinite(row[:-1]).all(1) & np.isfinite(row[1:]).all(1))
    p, r = row[first], row[first + 1] - row[first]
    i, j = np.triu_indices(len(first), 2)
    far = first[j] - first[i] > 1
    i, j = i[far], j[far]

    def cross(a, b):
        return a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]

    d, base = p[j] - p[i], cross(r[i], r[j])
    with np.errstate(divide="ignore", invalid="ignore"):
        s, t = cross(d, r[j]) / base, cross(d, r[i]) / base
    hit = (s >= 0) & (s <= 1) & (t >= 0) & (t <= 1)
    return first[i[hit]], first[j[hit]]


def clean(grid, quality, step):
    """Drop vertices until no cell is folded or far from square and no part of the sheet meets another part."""
    grid = grid.copy()
    rank = np.where(np.isfinite(quality), quality, 0)

    def drop(rows, cols):
        """Of the vertices of every group, a column each, drop the one with the least support."""
        worst = rank[rows, cols].argmin(0)
        k = np.arange(rows.shape[1])
        grid[rows[worst, k], cols[worst, k]] = np.nan

    for _ in range(200):
        a, b, c, d = grid[:-1, :-1], grid[1:, :-1], grid[:-1, 1:], grid[1:, 1:]
        n1, n2 = np.cross(b - a, c - a), np.cross(c - d, b - d)
        sides = np.stack([np.linalg.norm(x, axis=-1) for x in (b - a, d - c, c - a, d - b)])
        with np.errstate(invalid="ignore"):
            size = np.minimum(np.linalg.norm(n1, axis=-1), np.linalg.norm(n2, axis=-1))
            bad = ((n1 * n2).sum(-1) <= 0) | (size < 0.4 * step**2)
            bad |= (sides.max(0) > 1.6 * step) | (sides.min(0) < 0.5 * step)
        i, j = np.nonzero(bad)
        if not len(i):
            break
        drop(np.stack([i, i + 1, i, i + 1]), np.stack([j, j, j + 1, j + 1]))

    at = np.argwhere(np.isfinite(grid).all(-1))
    pairs = cKDTree(grid[tuple(at.T)]).query_pairs(0.35 * step, output_type="ndarray")
    a, b = at[pairs[:, 0]], at[pairs[:, 1]]
    far = abs(a - b).sum(1) >= 4
    drop(np.stack([a[far, 0], b[far, 0]]), np.stack([a[far, 1], b[far, 1]]))
    for r in range(len(grid)):
        while True:
            i, j = _crossings(grid[r, :, 1:])
            if not len(i):
                break
            cols = np.stack([i, i + 1, j, j + 1])
            drop(np.full_like(cols, r), cols)
    return grid, np.where(np.isfinite(grid).all(-1), quality, np.nan)


def flatten(sheets, index, step=20.0):
    """Grid, quality and facts of one sheet, or None if it is too small to hold a cell."""
    p = sheets.patches
    member = np.flatnonzero(sheets.label == index)
    u, v, w = sheets.links
    inside = sheets.label[u] == index
    u, v, w = np.searchsorted(member, u[inside]), np.searchsorted(member, v[inside]), w[inside].astype(float)
    n = len(member)
    _, part = connected_components(coo_matrix((w, (u, v)), (n, n)), directed=False)
    main = part == np.bincount(part).argmax()
    if main.sum() < 4:
        return None
    new = np.cumsum(main) - 1
    keep = main[u]
    u, v, w, member = new[u[keep]], new[v[keep]], w[keep], member[main]
    n = len(member)
    support = np.bincount(u, w, n) + np.bincount(v, w, n)
    quality = np.minimum(support / 12, 1) * np.minimum(p.side[member] / 1.5, 1)
    point = smooth(p.point[member], p.normal[member], u, v, w)
    chart, axes, stretch = unroll(point, p.normal[member], u, v, w)
    if np.linalg.matrix_rank(chart - chart.mean(0), tol=2.0) < 2:
        return None
    grid, quality = clean(*sample(point, chart, axes, quality, step), step)
    facts = {
        "patches": int(n),
        "turns": float(np.ptp(sheets.turn[member])),
        "median_stretch": float(np.median(stretch)),
    }
    return grid, quality, facts
