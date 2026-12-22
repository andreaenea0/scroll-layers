"""Oriented patches, the links between them and the conflicts between sheets that face each other.

Coordinates are native voxels in z, y, x order. Every normal points to the written (recto) side.
"""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from .native import find_patches, sample_normal

TOUCH = 4.0  # weight of a full contact between two coplanar patches
SLACK, BEND = 0.2, 8.0  # tolerated offset per unit of distance, and the penalty beyond it
TILT = 4.0  # penalty for normals that disagree by more than about 18 degrees
SPACING = 2.0  # penalty for a sudden change in the distance to the neighbouring sheets
ACROSS, DECAY, OFFSET = 2.0, 12.0, 1.0  # weight of a link across a gap, its decay with distance and with offset
RISE = 0.12  # largest offset per unit of distance across a gap


@dataclass
class Patches:
    point: np.ndarray  # n x 3, float32 like every real number here: a whole scroll has tens of millions of patches
    normal: np.ndarray  # n x 3, unit, toward the recto side
    size: np.ndarray  # voxels in the patch, close to its area in square voxels
    side: np.ndarray  # signed evidence for the recto side, in voxels; its size is a confidence
    facing: np.ndarray  # nearest sheet behind and in front, -1 if none
    gap: np.ndarray  # its distance

    def __len__(self):
        return len(self.point)


def patches(sheet, recto, origin, margin=0):
    """Cut the binary `sheet` volume into patches and turn every normal toward the recto side.

    Returns the patches and the touching pairs as rows of a, b, contacts. `recto` holds the signed distance to the recto face as uint8, (value - 128) / 25 voxels.
    """
    nodes, pairs, facing, gap = find_patches(sheet, margin)
    point, normal = nodes[:, :3] + [margin, 0, 0], nodes[:, 3:6].copy()
    profile = sample_normal(recto, point, normal, reach=3)
    side = (profile[:, 6] - profile[:, 0]) / 50
    back = side < 0
    normal[back] *= -1
    facing[back], gap[back] = facing[back][:, ::-1], gap[back][:, ::-1]
    real = (x.astype(np.float32) for x in (point + origin, normal, nodes[:, 6], abs(side)))
    return Patches(*real, facing, gap), pairs


def turning(normal, u, v):
    """Signed rotation about z from u to v; it fades out as the normals approach the z axis."""
    a, b = normal[u], normal[v]
    return np.arctan2(a[:, 2] * b[:, 1] - a[:, 1] * b[:, 2], abs((a * b).sum(1)))


def _edges(u, v, turn, weight):
    return u.astype(np.int32), v.astype(np.int32), turn.astype(np.float32), weight.astype(np.float32)


def _offsets(p, u, v):
    d = p.point[v] - p.point[u]
    out = np.maximum(abs((d * p.normal[u]).sum(1)), abs((d * p.normal[v]).sum(1)))
    return out, np.linalg.norm(d, axis=1)


def _spacing(p, u, v, cap=30.0):
    """Change in the distance to both neighbouring sheets, as a log ratio. Large where a link skips a sheet."""
    g = np.minimum(p.gap, cap)
    return abs(np.log(g[u] / g[v])).clip(0, 1.5).sum(1)


def links(p, pairs, reach=32.0, edge=9):
    """Attractive edges u, v, turn, weight: touching patches, then coplanar patches across small gaps."""
    u, v = pairs[:, 0], pairs[:, 1]
    dot = (p.normal[u] * p.normal[v]).sum(1)
    off, length = _offsets(p, u, v)
    weight = TOUCH * np.minimum(pairs[:, 2] / 20, 1)
    weight *= np.exp(-BEND * np.maximum(off / np.maximum(length, 4) - SLACK, 0) - TILT * np.maximum(0.95 - dot, 0))
    weight *= np.exp(-SPACING * _spacing(p, u, v))
    keep = dot > 0
    touching = u[keep], v[keep], weight[keep]

    rim = np.flatnonzero(np.bincount(pairs[:, :2].ravel(), minlength=len(p)) < edge)
    q = cKDTree(p.point[rim]).query_pairs(reach, output_type="ndarray")
    a, b = rim[q[:, 0]], rim[q[:, 1]]
    keep = (p.normal[a] * p.normal[b]).sum(1) > 0.93
    a, b = a[keep], b[keep]
    off, length = _offsets(p, a, b)
    keep = off < 1 + RISE * length
    keep &= ~np.isin(a * len(p) + b, u * len(p) + v)
    a, b, off, length = a[keep], b[keep], off[keep], length[keep]
    across = ACROSS * np.exp(-length / DECAY - OFFSET * off - SPACING * _spacing(p, a, b))

    u, v = np.r_[touching[0], a], np.r_[touching[1], b]
    return _edges(u, v, turning(p.normal, u, v), np.r_[touching[2], across])


def crossing(p, q, reach=26.0, edge=16):
    """Links from patches at the top of slab `p` to patches at the bottom of the next slab `q`."""
    a = np.flatnonzero(p.point[:, 0] > p.point[:, 0].max() - edge)
    b = np.flatnonzero(q.point[:, 0] < q.point[:, 0].min() + edge)
    near = cKDTree(q.point[b]).query_ball_point(p.point[a], reach)
    u = np.repeat(a, [len(x) for x in near])
    v = b[np.concatenate([np.array(x, int) for x in near])] + len(p)
    both = Patches(*(np.concatenate([getattr(p, k), getattr(q, k)]) for k in p.__dataclass_fields__))
    off, length = _offsets(both, u, v)
    keep = ((both.normal[u] * both.normal[v]).sum(1) > 0.9) & (off < 1 + 0.15 * length)
    u, v, off, length = u[keep], v[keep], off[keep], length[keep]
    weight = np.where(length < 11, TOUCH, ACROSS * np.exp(-length / DECAY))
    weight *= np.exp(-0.7 * off - SPACING * _spacing(both, u, v))
    return _edges(u, v - len(p), turning(both.normal, u, v), weight)


def conflicts(p, hops=6):
    """Pairs of patches with a sheet between them: follow the facing patch up to `hops` times.

    Such a pair can only belong to one sheet if that sheet turned on the way, so the edge forbids
    joining them at (nearly) the turn accumulated across the stack.
    """
    out = []
    for side in (0, 1):
        start = np.arange(len(p))
        now, turn = start.copy(), np.zeros(len(p))
        for _ in range(hops):
            step = p.facing[now, side]
            ok = step >= 0
            start, now, turn, step = start[ok], now[ok], turn[ok], step[ok]
            ok = (p.normal[now] * p.normal[step]).sum(1) > 0
            start, now, turn, step = start[ok], now[ok], turn[ok], step[ok]
            turn = turn + turning(p.normal, now, step)
            now = step
            ok = start != now
            out.append((start[ok], now[ok], turn[ok]))
    return [np.concatenate(x) for x in zip(*out)]
