"""Join patches into sheets: strong joins inside every slab first, then all pieces of all slabs together."""

from dataclasses import dataclass

import numpy as np

from .graph import Patches, conflicts, crossing, links
from .native import contract

CONFLICT = 0.5  # weight of one conflict, against at most 4 for one link
ACROSS = 2.0  # conflicts count this much more in the join of all slabs
STRONG = 6.0  # gain needed for a join inside a slab before the slabs meet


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


def _merge(u, v, turn, weight):
    """Sum the edges between the same two pieces, keeping half-turn bins apart."""
    swap = u > v
    u, v, turn = np.where(swap, v, u), np.where(swap, u, v), np.where(swap, -turn, turn)
    bins = np.round(turn / np.pi).astype(np.int64) + 64
    key = u.astype(np.int64) << 38 | v.astype(np.int64) << 7 | bins
    _, first, which = np.unique(key, return_index=True, return_inverse=True)
    size = np.bincount(which, abs(weight)) + 1e-9
    return u[first], v[first], np.bincount(which, turn * abs(weight)) / size, np.bincount(which, weight)


def solve_slab(p, strong=STRONG):
    a, b, turn, weight = links(p)
    c, d, across = conflicts(p)
    u, v, s = np.r_[a, c], np.r_[b, d], np.r_[turn, across]
    w = np.r_[weight, np.full(len(c), -CONFLICT)]
    label, at = contract(len(p), u, v, s, w, stop=strong)
    out = label[u] != label[v]
    u, v, s, w = u[out], v[out], s[out], w[out]
    between = _merge(label[u], label[v], s + at[u] - at[v], w)
    return Slab(p, (a, b, turn, weight), label, at, between)


def join(slabs):
    """`slabs` are consecutive in z and share no patches."""
    first = np.cumsum([0] + [len(s.patches) for s in slabs])
    edges, inner = [], []
    for k, s in enumerate(slabs):
        u, v, turn, weight = s.between
        edges.append((u + first[k], v + first[k], turn, np.where(weight < 0, ACROSS * weight, weight)))
        inner.append((s.links[0] + first[k], s.links[1] + first[k], *s.links[2:]))
        if k + 1 < len(slabs):
            t = slabs[k + 1]
            u, v, turn, weight = crossing(s.patches, t.patches)
            inner.append((u + first[k], v + first[k + 1], turn, weight))
            shifted = turn + s.turn[u] - t.turn[v]
            edges.append((s.label[u] + first[k], t.label[v] + first[k + 1], shifted, weight))
    label = np.concatenate([s.label + a for s, a in zip(slabs, first)])
    at = np.concatenate([s.turn for s in slabs])
    pieces, label = np.unique(label, return_inverse=True)
    u, v, turn, weight = (np.concatenate(x) for x in zip(*edges))
    sheet, shift = contract(len(pieces), np.searchsorted(pieces, u), np.searchsorted(pieces, v), turn, weight)
    at, label = at + shift[label], sheet[label]

    fields = {k: [getattr(s.patches, k) for s in slabs] for k in Patches.__dataclass_fields__}
    fields["pairs"] = [x + [a, a, 0] for x, a in zip(fields["pairs"], first)]
    fields["facing"] = [np.where(x < 0, -1, x + a) for x, a in zip(fields["facing"], first)]
    p = Patches(**{k: np.concatenate(x) for k, x in fields.items()})
    u, v, turn, weight = (np.concatenate(x) for x in zip(*inner))
    used = (label[u] == label[v]) & (abs(at[v] - at[u] - turn) < 0.5)
    order = np.argsort(-np.bincount(label, p.size, len(pieces)))  # largest sheet first
    rank = np.empty(len(pieces), int)
    rank[order] = np.arange(len(pieces))
    return Sheets(p, rank[label], at / (2 * np.pi), (u[used], v[used], weight[used]))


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
