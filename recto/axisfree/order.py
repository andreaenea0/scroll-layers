"""Number the windings: the order in which sheets are met along their normals, made consistent over the whole block."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components, minimum_spanning_tree

SMALL = 2000  # voxels; smaller sheets are skipped when counting, most of them are debris


def _laps(sheets):
    """Whole turns every patch is away from the first turn of its sheet. They change where the normal points to -x."""
    n = sheets.patches.normal
    angle = np.arctan2(n[:, 1], n[:, 2]) / (2 * np.pi)
    shift = np.exp(2j * np.pi * (sheets.turn - angle)) * sheets.patches.size
    sums = [np.bincount(sheets.label, part) for part in (shift.real, shift.imag)]
    start = np.arctan2(sums[1], sums[0]) / (2 * np.pi)
    return np.round(sheets.turn - angle - start[sheets.label]).astype(np.int64)


def _sum(a, b, step, lap, weight):
    """Add up equal rows of sheet a, sheet b, winding step and lap difference."""
    rows, which = np.unique(np.stack([a, b, step, lap], 1), axis=0, return_inverse=True)
    return rows, np.bincount(which.ravel(), weight)


def meetings(sheets, hops=6):
    """Rows of sheet a, sheet b, steps from a to b along the normal, laps from a to b, and their weight."""
    p, label, lap = sheets.patches, sheets.label, _laps(sheets)
    large = np.bincount(label, p.size) >= SMALL
    rows, weights = [], []
    for side in (0, 1):
        start = np.flatnonzero(large[label])
        now = start
        for hop in range(1, hops + 1):
            step = p.facing[now, side]
            start, now = start[step >= 0], step[step >= 0]
            same = (p.normal[start] * p.normal[now]).sum(1) > 0
            start, now = start[same], now[same]
            seen = large[label[now]]
            i, j = start[seen], now[seen]
            r, w = _sum(label[i], label[j], np.full(len(i), hop if side else -hop), lap[j] - lap[i], p.size[i] / hop)
            rows.append(r)
            weights.append(w)
    rows, which = np.unique(np.concatenate(rows), axis=0, return_inverse=True)
    return rows, np.bincount(which.ravel(), np.concatenate(weights))


def _heaviest(group, value, weight):
    """For every group its heaviest value and how much more it weighs than all others; groups come out sorted."""
    rows, which = np.unique(np.stack([group, value], 1), axis=0, return_inverse=True)
    total = np.bincount(which.ravel(), weight)
    order = np.lexsort((-total, rows[:, 0]))
    first = order[np.unique(rows[order, 0], return_index=True)[1]]
    everything = np.bincount(np.unique(rows[:, 0], return_inverse=True)[1], total)
    return rows[first, 0], rows[first, 1], 2 * total[first] - everything


def _median(group, value, weight):
    """For every group the weighted median of its values; groups come out sorted."""
    order = np.lexsort((value, group))
    group, value, reached = group[order], value[order], np.cumsum(weight[order])
    name, first = np.unique(group, return_index=True)
    last = np.r_[first[1:], len(group)] - 1
    before = np.r_[0, reached][first]
    return name, value[np.minimum(np.searchsorted(reached, (before + reached[last]) / 2), last)]


def _solve(count, a, b, step, weight, rounds=100):
    """Integers with number[b] - number[a] = step for as much weight as possible: strongest tree first, then medians."""
    other = a != b
    a, b, step, weight = a[other], b[other], step[other], weight[other]
    if not len(a):
        return np.zeros(count, np.int64)
    pair, most, margin = _heaviest(a * count + b, step, weight)
    u, v = pair // count, pair % count
    graph = coo_matrix((-np.maximum(margin, 1e-3), (u, v)), (count, count)).tocsr()
    tree = minimum_spanning_tree(graph)
    tree = (tree + tree.T).tocsr()
    known = dict(zip(pair.tolist(), most.tolist()))
    number = np.zeros(count, np.int64)
    for root in np.unique(connected_components(tree, directed=False)[1], return_index=True)[1]:
        order, before = breadth_first_order(tree, root, directed=False)
        for i in order[1:].tolist():
            j = int(before[i])
            number[i] = number[j] + (known[j * count + i] if j * count + i in known else -known[i * count + j])
    random = np.random.default_rng(0)
    for _ in range(rounds):
        sheet, wish = _median(a, number[b] - step, weight)
        moving = np.flatnonzero((wish != number[sheet]) & (random.random(len(sheet)) < 0.5))  # half, against flips
        if (wish == number[sheet]).all():
            break
        number[sheet[moving]] = wish[moving]
    return number


def windings(sheets):
    """Winding number of every patch, counted toward the recto side from an arbitrary zero, and for every sheet
    the share of its meetings that agree with the numbers. Sheets that meet no other sheet get no number (share 0)."""
    rows, weight = meetings(sheets)
    a, b, step, lap = rows.T
    count = len(np.bincount(sheets.label))
    found = []
    for spiral in (0, 1, -1):  # does one turn along the sheet lead to the next winding, to the previous one, or not?
        number = _solve(count, a, b, step - spiral * lap, weight)
        fits = number[b] - number[a] == step - spiral * lap
        found.append((weight[fits].sum(), spiral, number, fits))
    _, spiral, number, fits = max(found, key=lambda x: x[0])
    share = np.bincount(a, weight * fits, count) / np.maximum(np.bincount(a, weight, count), 1e-9)
    return number[sheets.label] + spiral * _laps(sheets), share
