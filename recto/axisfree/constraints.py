"""Relative winding annotations for the spiral fit of the Vesuvius Challenge, from the sheets of this package.

A step goes from a patch along its normal to the next sheet outward. The recto side faces the centre of a scroll, so
outward is away from the recto side: no centre line is needed. Every step gets a trust between 0 and 1. A chain is a row
of trusted steps, and its points say how many windings lie between them. A line follows one sheet, like a fibre traced by
hand, and says that all its points lie on one sheet. Steps with less trust go to a file of their own for a person to
check."""

import itertools
import json

import numpy as np
from scipy.spatial import cKDTree

NEAR, REACH = 200, 100.0  # patches compared around a step, and how far away in voxels
MARGIN, SAMPLES = 4.0, 24  # voxels left out at both ends of a step, and samples between them
SLAB = 192
# Logistic fit on PHerc. 500P2 (z 4992-5951) and the crown of PHerc. 139 against the public windings, same weight each
WEIGHTS = np.array([-0.40, 5.84, 0.41, 2.97, 1.50, -1.92, -3.46, -6.31])


def _between(field, start, end):
    """Largest crest value, 0 to 1, on the open part of every segment: a faint sheet there was perhaps missed."""
    length = np.linalg.norm(end - start, axis=1)
    skip = np.minimum(MARGIN / length, 0.45)[:, None]
    along = skip + (1 - 2 * skip) * np.linspace(0, 1, SAMPLES)
    voxel = np.rint(start[:, None] + (end - start)[:, None] * along[..., None]).astype(np.int32).reshape(-1, 3)
    value = np.zeros(len(voxel), np.uint8)
    slab = (voxel[:, 0] - field.low[0]) // SLAB
    for k in np.unique(slab):
        z0 = int(field.low[0] + k * SLAB)
        volumes = field.read(z0, z0 + SLAB)
        if volumes is None:
            continue
        crest, _, origin = volumes
        here = np.flatnonzero(slab == k)
        at = voxel[here] - origin
        inside = ((at >= 0) & (at < crest.shape)).all(1)
        value[here[inside]] = crest[tuple(at[inside].T)]
    return value.reshape(-1, SAMPLES).max(1) / 255


def clues(sheets, number, field):
    """Every patch with a sheet behind it, that sheet's patch, and what tells a good step from a bad one.

    Every recto side faces the centre, so two patches that face each other are not a step. A sheet in air is none either."""
    p, label = sheets.patches, sheets.label
    behind = p.facing[:, 0]
    a = np.flatnonzero(behind >= 0)
    a = a[np.einsum("ij,ij->i", p.normal[a], p.normal[behind[a]]) > 0]
    light = field.in_air(sheets)
    if light:
        a = a[~light[0][label[a]] & ~light[0][label[behind[a]]]]
    b = behind[a]
    size = np.bincount(label, p.size)
    met = np.where(behind >= 0, label[behind], -1)
    tree, agree = cKDTree(p.point), np.empty(len(a))
    for i in range(0, len(a), 20000):
        u, v = a[i : i + 20000], b[i : i + 20000]
        near = tree.query(p.point[u], NEAR, distance_upper_bound=REACH, workers=-1)[1]
        inside = near < len(p)
        near[~inside] = 0
        same = inside & (label[near] == label[u][:, None])
        agree[i : i + 20000] = (same & (met[near] == label[v][:, None])).sum(1) / same.sum(1)
    away = abs(number[a] - number[b] - 1)  # the winding numbers ask for one winding outward
    clue = np.stack(
        [
            agree,  # share of the patches around it, on its sheet, that meet the same sheet
            np.minimum(np.linalg.norm(p.point[b] - p.point[a], axis=1), 12) / 12,
            np.log10(np.minimum(size[label[a]], size[label[b]])),
            away == 0,
            away >= 2,
            abs(p.normal[a, 0]),
            _between(field, p.point[a], p.point[b]),
            np.ones(len(a)),
        ],
        1,
    )
    return a, b, clue


def steps(sheets, number, field):
    """For every patch the patch one winding outward (-1 if none) and the trust in it, 0 to 1."""
    a, b, clue = clues(sheets, number, field)
    outward, trust = np.full(len(number), -1, np.int64), np.zeros(len(number), np.float32)
    outward[a], trust[a] = b, 1 / (1 + np.exp(-clue @ WEIGHTS))
    return outward, trust


def chains(sheets, outward, spacing=100.0, longest=60, shortest=3):
    """Lists of patches, each one winding outward from the one before, about `spacing` voxels apart along the sheets.

    A list that comes back to one of its own patches holds a wrong step somewhere, so it is left out. One of more than
    `longest` patches is cut, and each part starts with the last patch of the one before."""
    point = sheets.patches.point
    length = np.ones(len(point), np.int32)
    for _ in range(longest - 1):
        known = outward >= 0
        longer = np.ones_like(length)
        longer[known] = np.minimum(1 + length[outward[known]], longest)
        if (longer == length).all():
            break
        length = longer
    first = length >= shortest
    first[outward[outward >= 0]] = False  # start where no other chain comes from
    start = np.flatnonzero(first)
    start = start[np.argsort(-length[start], kind="stable")]
    taken, out = set(), []
    for s in start.tolist():
        whole, seen = [s], {s}
        while (after := int(outward[whole[-1]])) >= 0 and after not in seen:
            whole.append(after)
            seen.add(after)
        if after >= 0:
            continue
        for i in range(0, len(whole) - 1, longest - 1):
            chain = whole[i : i + longest]
            cells = {(int(sheets.label[k]), *(point[k] // spacing).astype(int).tolist()) for k in chain}
            if len(chain) >= shortest and len(cells & taken) * 2 <= len(cells):
                taken |= cells
                out.append(chain)
    return out


def _points(xyz, first, winding=None):
    """Points of one collection, numbered from `first`."""
    out = {}
    for i, c in enumerate(xyz):
        out[str(first + i)] = {"creation_time": 0, "p": [round(float(v), 2) for v in c]}
        if winding is not None:
            out[str(first + i)]["wind_a"] = float(winding[i])
    return out


def _write(path, found):
    """`found` holds name, colour, metadata, points in x, y, z and windings or None. Returns collections and points."""
    collections, count = {}, 0
    for i, (name, color, metadata, xyz, winding) in enumerate(found, 1):
        collections[str(i)] = {
            "name": name,
            "color": color,
            "metadata": {"winding_is_absolute": False, **metadata},
            "points": _points(xyz, count + 1, winding),
        }
        count += len(xyz)
    path.write_text(json.dumps({"vc_pointcollections_json_version": "1", "collections": collections}), encoding="utf-8")
    return len(collections), count


def write_relative(path, sheets, number, field, trusted=0.95, spacing=100.0, piece=None, known=None):
    """Write the chains as VC3D point collections, steps below the trust left out. Returns how many chains and points.

    Points are x, y, z in voxels of level zero. `spacing` counts voxels of the tiles. With the pieces of trust.py, a
    step also needs a piece at both ends. `known` is the result of `steps`, if it is there already."""
    outward, trust = known or steps(sheets, number, field)
    outward = outward.copy()
    outward[trust < trusted] = -1
    if piece is not None:
        outward[(piece < 0) | (piece[outward] < 0)] = -1
    found = []
    for i, chain in enumerate(chains(sheets, outward, spacing), 1):
        own = [round(float(t), 3) for t in trust[chain[:-1]]]
        found.append(
            (
                f"axisfree_{i:05d}",
                [0.1, 0.6, 0.9],
                {"least_trust": min(own), "trust": own},
                field.level_zero(sheets.patches.point[chain])[:, ::-1],
                range(len(chain)),
            )
        )
    return _write(path, found)


def write_doubtful(path, sheets, number, field, trusted=0.95, least=0.5, spacing=100.0, known=None):
    """Write single steps with a trust between `least` and `trusted`, for a person to check. One per `spacing` voxels."""
    outward, trust = known or steps(sheets, number, field)
    point = sheets.patches.point
    k = np.flatnonzero((outward >= 0) & (trust >= least) & (trust < trusted))
    cell = np.c_[sheets.label[k], sheets.label[outward[k]], (point[k] // spacing).astype(np.int64)]
    order = np.argsort(trust[k], kind="stable")
    k = k[order[np.unique(cell[order], axis=0, return_index=True)[1]]]
    found = [
        (
            f"check_{i:05d}_{trust[a]:.2f}",
            [0.9, 0.5, 0.1],
            {"trust": round(float(trust[a]), 3)},
            field.level_zero(point[[a, outward[a]]])[:, ::-1],
            (0, 1),
        )
        for i, a in enumerate(k[np.argsort(trust[k], kind="stable")], 1)
    ]
    return _write(path, found)


def lines(grid, step, spacing=100.0, dense=40.0, shortest=4):
    """Rows of a flattened sheet, `spacing` voxels apart, with a point every `dense` voxels. Rows run round the scroll."""
    ok = np.isfinite(grid).all(-1)
    every, along = max(1, round(spacing / step)), max(1, round(dense / step))
    out = []
    for r in range(every // 2, len(grid), every):
        edge = np.diff(np.r_[0, ok[r].astype(np.int8), 0])
        for a, b in zip(np.flatnonzero(edge == 1), np.flatnonzero(edge == -1), strict=True):
            line = grid[r, a:b:along]
            if len(line) >= shortest:
                out.append(line)
    return out


def split(line, point, piece, near=8.0, shortest=4):
    """Runs of a line that stay on one piece of its sheet (see trust.py), in voxels of the tiles.

    `point` and `piece` are the patches of that sheet. A point belongs to the nearest one within `near` voxels."""
    distance, at = cKDTree(point).query(line, distance_upper_bound=near)
    found = np.isfinite(distance)
    own = np.where(found, np.r_[piece, -1][at], -1)
    cut = np.r_[0, np.flatnonzero(np.diff(own)) + 1, len(line)]
    return [line[a:b] for a, b in itertools.pairwise(cut) if own[a] >= 0 and b - a >= shortest]


def write_same(path, named):
    """Write lines as same-winding collections: they carry no winding. `named` holds pairs of a surface name and a line.

    The lines are written as they are, so take them from a surface in voxels of level zero."""
    found = [
        (f"line_{i:05d}_{n}", [0.2, 0.8, 0.3], {"surface": n}, x[:, ::-1], None) for i, (n, x) in enumerate(named, 1)
    ]
    return _write(path, found)
