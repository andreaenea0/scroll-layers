"""Relative winding annotations for the spiral fit of the Vesuvius Challenge, from the sheets of this package.

A step goes from a patch along its normal to the next sheet outward. The recto side faces the centre of a scroll, so
outward is away from the recto side: no centre line is needed. Every step gets a trust between 0 and 1. A chain is a row
of trusted steps, and its points say how many windings lie between them."""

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
    """Every patch with a sheet behind it, that sheet's patch, and what tells a good step from a bad one."""
    p, label = sheets.patches, sheets.label
    behind = p.facing[:, 0]
    a = np.flatnonzero(behind >= 0)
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
    """Lists of patches, each one winding outward from the one before, about `spacing` voxels apart along the sheets."""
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
        chain = [s]
        while len(chain) < longest and outward[chain[-1]] >= 0:
            chain.append(int(outward[chain[-1]]))
        cells = {(int(sheets.label[k]), *(point[k] // spacing).astype(int).tolist()) for k in chain}
        if len(cells & taken) * 2 <= len(cells):
            taken |= cells
            out.append(chain)
    return out


def write_relative(path, sheets, number, field, trusted=0.95, spacing=100.0):
    """Write the chains as VC3D point collections, steps below the trust left out. Returns how many chains and points."""
    outward, trust = steps(sheets, number, field)
    outward[trust < trusted] = -1
    collections, identity = {}, 0
    found = chains(sheets, outward, spacing)
    for i, chain in enumerate(found, 1):
        points = {}
        for winding, k in enumerate(chain):
            identity += 1
            xyz = [round(float(c), 2) for c in sheets.patches.point[k][::-1]]
            points[str(identity)] = {"creation_time": 0, "p": xyz, "wind_a": float(winding)}
        least = round(float(trust[chain[:-1]].min()), 3)
        collections[str(i)] = {
            "name": f"axisfree_{i:05d}",
            "color": [0.1, 0.6, 0.9],
            "metadata": {"winding_is_absolute": False, "least_trust": least},
            "points": points,
        }
    path.write_text(json.dumps({"vc_pointcollections_json_version": "1", "collections": collections}), encoding="utf-8")
    return len(found), identity
