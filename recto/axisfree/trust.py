"""Cut sheets into pieces that stay on one winding, with a confidence for every patch.

    loose = trust.links(slabs)                  # before solve.join, which releases the links
    sheets = solve.join(slabs)
    piece, confidence = trust.certify(sheets, loose, trust.crest(sheets.patches, field))

`piece` is -1 where a patch should be left out. A piece follows one sheet without a jump to its neighbours. Where a
sheet goes round the scroll more than once its piece does too: compare `sheets.turn` before calling two patches the
same winding. Lengths are in voxels of about 9 um.
Nothing is fitted to the scroll at hand and neither the CT nor a reference is read.

1. A sheet is cut where its connection is narrow. Patches in cubes of CELL voxels are nodes, tied by the weight of
   their links. A node is firm when it and the nodes around it keep at least FIRM of the weight of an intact sheet.
   Connected firm nodes are cores, every other node joins the core it is best tied to, and two cores never join. In an
   otherwise intact sheet this cuts necks up to 24 voxels wide, and wider ones where the links are weak.
2. A place is risky where the crest is weak or where the sheet touches other sheets, both averaged over about REACH
   voxels along the sheet. Patches above the risk that belongs to `level` are left out, and what is left of a piece is
   split into connected parts.
"""

import itertools

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .graph import crossing
from .native import sample_normal

CELL, CORE = 16, 4000  # voxels, voxels
INTACT, FIRM = 0.87, 0.60  # weight of a cube in an intact sheet over 2 CELL, and the share of it that is firm
REACH = 64.0  # voxels
CREST, CREST_UNIT, TOUCH_UNIT = 0.86, 0.093, 0.348  # crest of a clean sheet, and one unit of risk for each sign
SMALLEST = 11400  # voxels, 0.01 cm2 at 9.4 um
# Risk, and the share of far pairs (200 voxels and more) on one winding when every patch below it is kept. The lower of
# the two development scrolls (PHerc. 139 crown, PHerc. 500P2) on the published references, mean of six cube positions.
RISK = np.array([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 9.0])
SAFE = np.array([0.995, 0.9943, 0.9934, 0.9919, 0.9896, 0.9879, 0.9867, 0.9846, 0.9826, 0.979, 0.9775])
LEVEL = 0.9919  # at least 0.991 on both development scrolls for every cube position tried


def links(slabs):
    """All links u, v, turn, weight, numbered through the slabs, including those between different sheets."""
    first = np.cumsum([0] + [len(s.patches) for s in slabs])
    out = []
    for k, s in enumerate(slabs):
        u, v, turn, weight = s.links
        out.append((u + first[k], v + first[k], turn, weight))
        if k + 1 < len(slabs):
            u, v, turn, weight = crossing(s.patches, slabs[k + 1].patches)
            out.append((u + first[k], v + first[k + 1], turn, weight))
    u, v, turn, weight = (np.concatenate(x) for x in zip(*out))
    keep = weight > 0.01
    return u[keep], v[keep], turn[keep], weight[keep].astype(float)


def crest(patches, field, step=192):
    """Mean crest probability on every patch."""
    out = np.zeros(len(patches))
    z = patches.point[:, 0]
    for low in range(field.low[0], field.high[0], step):
        here = np.flatnonzero((z >= low) & (z < low + step))
        if len(here):
            volume, _, origin = field.read(max(low - 8, field.low[0]), min(low + step + 8, field.high[0]))
            out[here] = sample_normal(volume, patches.point[here] - origin, patches.normal[here], 0, 3, 1)[:, 0]
    return out / 255


def _parts(n, u, v):
    return connected_components(coo_matrix((np.ones(len(u), np.int8), (u, v)), (n, n)), directed=False)[1]


class _Graph:
    """Connected bits of the sheets inside cubes, and the weight that ties them."""

    def __init__(self, point, size, u, v, weight, shift):
        cube = np.floor(point / CELL + shift).astype(np.int64)
        cube -= cube.min(0)
        shape = cube.max(0) + 1
        key = (cube[:, 0] * shape[1] + cube[:, 1]) * shape[2] + cube[:, 2]
        near = (key[u] == key[v]) & (weight > 0.05)
        self.node = _parts(len(size), u[near], v[near])
        self.n = n = self.node.max() + 1
        self.area = np.bincount(self.node, size, n)
        i, j = self.node[u], self.node[v]
        out = i != j
        pair, which = np.unique(np.minimum(i, j)[out].astype(np.int64) * n + np.maximum(i, j)[out], return_inverse=True)
        self.i, self.j, self.weight = pair // n, pair % n, np.bincount(which, weight[out], len(pair))
        a, b = np.r_[self.i, self.j], np.r_[self.j, self.i]
        order = np.argsort(a, kind="stable")
        self.row, self.next = a[order], b[order]
        self.degree = np.bincount(a, minlength=n)
        self.first = np.r_[0, np.cumsum(self.degree)]

    def firmness(self):
        """Weight of every node after one erosion and one dilation; 1 in an intact sheet."""
        x = np.bincount(self.i, self.weight, self.n) + np.bincount(self.j, self.weight, self.n)
        x /= 2 * CELL * INTACT
        tied = np.flatnonzero(self.degree)
        if len(tied):
            for f in (np.minimum, np.maximum):
                y = x.copy()
                y[tied] = f(x[tied], f.reduceat(x[self.next], self.first[tied]))
                x = y
        return x

    def mean(self, value):
        return np.bincount(self.node, value, self.n) / self.area

    def spread(self, total):
        """`total` per voxel of area, averaged along the sheet over about REACH voxels."""
        degree, a, m = np.maximum(self.degree, 1), total.astype(float), self.area.copy()
        for _ in range(round((REACH / CELL) ** 2 / 2)):
            a = (a + np.bincount(self.next, (a / degree)[self.row], self.n)) / 2
            m = (m + np.bincount(self.next, (m / degree)[self.row], self.n)) / 2
        return a / m


def _flood(n, i, j, order, core):
    """Follow the edges in the given order and join nodes, but never two different cores (core >= 0)."""
    parent, core = list(range(n)), core.tolist()

    def root(a):
        while parent[a] != a:
            parent[a] = a = parent[parent[a]]
        return a

    for a, b in zip(i[order].tolist(), j[order].tolist()):
        a, b = root(a), root(b)
        if a != b and (core[a] < 0 or core[b] < 0 or core[a] == core[b]):
            parent[b] = a
            core[a] = max(core[a], core[b])
    return np.array([root(a) for a in range(n)])


def assess(sheets, loose, crests):
    """Piece of every patch after the cuts, and its risk. No patch is left out yet."""
    p, (u, v, turn, weight) = sheets.patches, loose
    one = sheets.label[u] == sheets.label[v]
    inside = one & (abs((sheets.turn[v] - sheets.turn[u]) * 2 * np.pi - turn) < 0.5)
    a, b, w = u[inside], v[inside], weight[inside]
    size = p.size.astype(float)
    shifts = [0.25 + np.array(s) for s in itertools.product((0, 0.5), repeat=3)]
    firm, base = np.zeros(len(size)), None
    for shift in shifts:  # the cuts must not depend on where the cubes fall
        g = _Graph(p.point, size, a, b, w, shift)
        base = base or g
        firm += g.firmness()[g.node] / len(shifts)
    firm = base.mean(firm * size)
    ok = firm >= FIRM
    keep = ok[base.i] & ok[base.j]
    part = _parts(base.n, base.i[keep], base.j[keep])
    core = np.where(ok & (np.bincount(part, base.area * ok)[part] >= CORE), part, -1)
    order = np.argsort(-np.minimum(firm[base.i], firm[base.j]), kind="stable")
    piece = _flood(base.n, base.i, base.j, order, core)

    touch = np.bincount(u[~one], weight[~one], len(size)) + np.bincount(v[~one], weight[~one], len(size))
    weak = np.maximum(CREST - base.spread(np.bincount(base.node, crests * size, base.n)), 0)
    touch = base.spread(np.bincount(base.node, touch, base.n)) * CELL**2
    risk = (weak / CREST_UNIT + np.sqrt(touch) / TOUCH_UNIT) / 2
    return piece[base.node], risk[base.node], (a, b)


def certify(sheets, loose, crests, level=LEVEL, smallest=SMALLEST):
    """Piece (-1 = leave out) and confidence of every patch.

    The confidence of a patch is the share of far pairs that were on one winding on the development scrolls when every
    patch at least as safe was kept, 0.995 at most. `level` is the lowest confidence kept.
    """
    piece, risk, (a, b) = assess(sheets, loose, crests)
    confidence = np.interp(risk, RISK, SAFE)
    ok = confidence >= level - 1e-9
    keep = ok[a] & ok[b] & (piece[a] == piece[b])
    part = _parts(len(risk), a[keep], b[keep])
    size = np.where(ok, sheets.patches.size, 0).astype(float)
    ok &= np.bincount(part, size)[part] >= smallest
    out = np.full(len(risk), -1)
    kept, number = np.unique(part[ok], return_inverse=True)
    order = np.argsort(-np.bincount(number, size[ok], len(kept)), kind="stable")  # largest piece first
    rank = np.empty(len(kept), int)
    rank[order] = np.arange(len(kept))
    out[ok] = rank[number]
    return out, confidence
