"""Join patches into sheets: clear joins inside every slab first, then all pieces of all slabs together."""

from dataclasses import dataclass

import numpy as np

from .graph import Patches, conflicts, crossing, links
from .native import contract

CONFLICT = 1.0  # weight of one conflict, against at most 4 for one link
CLEAR = 1.0  # gain needed for a join inside a slab before the slabs meet


@dataclass
class Slab:
    patches: Patches
    links: tuple
    label: np.ndarray
    turn: np.ndarray
    between: tuple  # edges between the pieces of this slab, summed


@dataclass
class Sheets:
    patches: Patches
    label: np.ndarray  # sheet of every patch
    turn: np.ndarray  # turns of every patch along its sheet
    links: tuple  # u, v, weight of the links used inside sheets

    def __post_init__(self):
        sheet, count = self.label[self.links[0]], self.label.max() + 1
        self._order, order = np.argsort(self.label, kind="stable"), np.argsort(sheet, kind="stable")
        self.links = tuple(x[order] for x in self.links)
        self._first = np.r_[0, np.cumsum(np.bincount(self.label, minlength=count))]
        self._first_link = np.r_[0, np.cumsum(np.bincount(sheet, minlength=count))]

    def __getitem__(self, k):
        """Patches of sheet k, and its links as positions among them."""
        member = self._order[self._first[k] : self._first[k + 1]]
        u, v, w = (x[self._first_link[k] : self._first_link[k + 1]] for x in self.links)
        return member, np.searchsorted(member, u), np.searchsorted(member, v), w.astype(float)


def _merge(u, v, turn, weight):
    """Sum the edges between the same two pieces, keeping half-turn bins apart."""
    swap = u > v
    u, v, turn = np.where(swap, v, u), np.where(swap, u, v), np.where(swap, -turn, turn)
    bins = np.clip(np.round(turn / np.pi) + 64, 0, 127).astype(np.int64)
    key = u.astype(np.int64) << 38 | v.astype(np.int64) << 7 | bins
    _, first, which = np.unique(key, return_index=True, return_inverse=True)
    size = np.bincount(which, abs(weight)) + 1e-9
    return u[first], v[first], np.bincount(which, turn * abs(weight)) / size, np.bincount(which, weight)


def solve_slab(p, pairs, clear=CLEAR):
    a, b, turn, weight = links(p, pairs)
    c, d, across = conflicts(p)
    u, v, s = np.r_[a, c], np.r_[b, d], np.r_[turn, across]
    w = np.r_[weight, np.full(len(c), -CONFLICT)]
    label, at = contract(len(p), u, v, s, w, stop=clear)
    out = label[u] != label[v]
    u, v, s, w = u[out], v[out], s[out], w[out]
    between = _merge(label[u], label[v], s + at[u] - at[v], w)
    return Slab(p, (a, b, turn, weight), label, at, between)


def join(slabs):
    """`slabs` are consecutive in z and share no patches. Their links are released on the way."""
    first = np.cumsum([0] + [len(s.patches) for s in slabs])
    edges, between = [], []
    for k, s in enumerate(slabs):
        u, v, turn, weight = s.between
        edges.append((u + first[k], v + first[k], turn, weight))
        if k + 1 < len(slabs):
            t = slabs[k + 1]
            u, v, turn, weight = crossing(s.patches, t.patches)
            between.append((u, v, turn, weight))
            shifted = turn + s.turn[u] - t.turn[v]
            edges.append((s.label[u] + first[k], t.label[v] + first[k + 1], shifted, weight))
    label = np.concatenate([s.label + a for s, a in zip(slabs, first)])
    at = np.concatenate([s.turn for s in slabs])
    pieces, label = np.unique(label, return_inverse=True)
    u, v, turn, weight = (np.concatenate(x) for x in zip(*edges))
    sheet, shift = contract(len(pieces), np.searchsorted(pieces, u), np.searchsorted(pieces, v), turn, weight)
    at, label = at + shift[label], sheet[label]

    fields = {k: [getattr(s.patches, k) for s in slabs] for k in Patches.__dataclass_fields__}
    fields["facing"] = [np.where(x < 0, -1, x + a) for x, a in zip(fields["facing"], first.astype(np.int32))]
    p = Patches(**{k: np.concatenate(x) for k, x in fields.items()})
    used = []
    for k, s in enumerate(slabs):
        for (u, v, turn, weight), step in ((s.links, k), *((e, k + 1) for e in between[k : k + 1])):
            u, v = u + np.int32(first[k]), v + np.int32(first[step])
            keep = (label[u] == label[v]) & (abs(at[v] - at[u] - turn) < 0.5)
            used.append((u[keep], v[keep], weight[keep]))
        s.links = None
    order = np.argsort(-np.bincount(label, p.size, len(pieces)))  # largest sheet first
    rank = np.empty(len(pieces), int)
    rank[order] = np.arange(len(pieces))
    return Sheets(p, rank[label], at / (2 * np.pi), tuple(np.concatenate(x) for x in zip(*used)))


def next_sheets(sheets, share=0.1):
    """For both sides of every sheet, the sheets it faces there: {(sheet, side): [(other, share), ...]}.

    Side 1 is in front of the written face, side 0 behind it. The share is that of the area facing anything.
    """
    p, out = sheets.patches, {}
    for side in (0, 1):
        seen = np.flatnonzero(p.facing[:, side] >= 0)
        pair = sheets.label[seen].astype(np.int64) << 32 | sheets.label[p.facing[seen, side]]
        key, which = np.unique(pair, return_inverse=True)
        area = np.bincount(which, p.size[seen])
        a, b = key >> 32, key & 0xFFFFFFFF
        part = area / np.bincount(a, area)[a]
        keep = (part >= share) & (a != b)
        order = np.lexsort((-part[keep], a[keep]))
        for i, j, x in zip(a[keep][order], b[keep][order], part[keep][order]):
            out.setdefault((int(i), side), []).append((int(j), round(float(x), 2)))
    return out
