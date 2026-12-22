# SPDX-License-Identifier: MIT
"""Recover a CT contour between sparse marks, using adjacent sections in motion.

Work in the native XY scan frame. Mark an ordered chain in one section.
No winding center, segmentation or weights are needed.
"""
import argparse
import json
from pathlib import Path
from . import folio, carry
import numpy as np
from scipy import ndimage as ndi
import cv2


def average(w, vel, k, h=36, scale=16, step=2):
    """Warp nearby slices onto the marked plane before accumulating edge evidence."""
    H, W = (w.hi - w.lo)[::-1]
    y, x = np.indices((H // 4, W // 4), dtype="f")
    seed = np.stack([x, y], -1) * 4 + 1.5

    def move(p, t, sign):
        def at(p, m):
            a = p / 12 - 0.5
            l = int(np.floor(m))
            b = m - l

            def look(i):
                return cv2.remap(vel[i], a, None, cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)

            return look(l) * (1 - b) + look(l + 1) * b

        x = at(p, t + 7.5)
        return p + 4 * sign * at(p + 2 * sign * x, t + 7.5 + 0.5 * sign)

    gx, gy = np.indices((H, W), dtype="f")[::-1]
    loc = np.stack([gx, gy], -1)
    acc = np.zeros((H, W), "f")
    energy = np.zeros((H // 2, W // 2, 3), "f")
    den = 0.0
    # Integrate both ways, then visit the source slices in increasing Z.
    track = {0: seed}
    for side in (-1, 1):
        for j in range(1, h + 1):
            t = side * (j - 1)
            if k + t + side < -6 or k + t + side >= len(w.zs) + 5:
                break
            track[t + side] = move(track[t], k + t, side)
    for t, pos in sorted(track.items()):
        if t % step:
            continue
        z = int(w.zs[0]) + 4 * (k + t)
        a = np.float32(np.exp(-0.5 * (t / scale) ** 2))
        source = (
            w.read(z - 1).astype("f") + 2 * w.read(z).astype("f") + w.read(z + 1).astype("f")
        ) * 0.25
        delta = cv2.resize(pos - seed, (W, H), interpolation=cv2.INTER_CUBIC)
        warped = cv2.remap(source, loc + delta, None, cv2.INTER_LINEAR)
        plane = cv2.GaussianBlur(warped, (0, 0), 1.25)
        den += a
        acc += a * plane
        dx = cv2.Sobel(plane, cv2.CV_32F, 1, 0, scale=0.125)[::2, ::2].copy()
        dy = cv2.Sobel(plane, cv2.CV_32F, 0, 1, scale=0.125)[::2, ::2].copy()
        power = dx * dx + dy * dy
        wt = a / np.sqrt(20 + power)
        energy[..., 0] += wt * (dy * dy - dx * dx)
        energy[..., 1] -= wt * 2 * dx * dy
        energy[..., 2] += wt * power
    return acc / den, energy / den


def ribbon(data, sigma):
    img, tensor = data
    g = cv2.GaussianBlur(tensor, (0, 0), sigma * 0.5)
    field = g[..., :2] / (g[..., 2:3] + 0.025)
    return cv2.resize(field, (img.shape[1], img.shape[0]), interpolation=cv2.INTER_LINEAR)


def reward(xy, F, img, n, polarity=1):
    """Signed evidence for a transition with the brighter material on the indicated side."""
    g = cv2.remap(F, xy, None, cv2.INTER_LINEAR)
    angle = 0.5 * np.arctan2(g[..., 1], g[..., 0])
    nt = np.stack([np.sin(angle), -np.cos(angle)], -1)
    nt *= np.where((nt * n).sum(-1) < 0, -1.0, 1.0)[..., None] * polarity

    def at(k):
        return cv2.remap(img, xy + nt * k, None, cv2.INTER_LINEAR)

    inner = at(-5)
    on = at(0)
    outer = at(3)
    strength = np.tanh(((0.8 * on + 0.2 * outer) - inner) / 35)
    mask = np.clip((108 - (on * 0.7 + outer * 0.3)) / 60, 0, 1)
    return g, strength - 0.75 * mask


def prepare(F, img, start, end, stride=3, polarity=1):
    length = np.linalg.norm(end - start)
    n = max(2, round(length / stride))
    step = length / n
    v = (end - start) / length
    perp = np.array([v[1], -v[0]])
    width = min(500, round(length * 0.46 + 30))
    offset = np.arange(-width, width + 1)
    xy = (np.linspace(start, end, n + 1)[:, None] + perp * offset[None, :, None]).astype("f")
    g, p = reward(xy, F, img, perp, polarity)
    return xy, g, p, step, v, perp


def search(items, scale=14.0, density=0.9, bend=0.18, shift=10):
    """Keep the lowest cost and the arriving slope at each chord station and depth.

    This is an approximation for the curvature term. A different arrival
    direction at the same depth might yield a lower cost farther along.
    """
    xy, g, p, step, v, perp = items
    width = len(xy[0]) // 2
    slopes = np.arange(-shift, shift + 1)
    vec = v * step + slopes[:, None] * perp
    length = np.linalg.norm(vec, axis=-1)
    v = vec / length[:, None]
    normal = np.array([v[:, 0] ** 2 - v[:, 1] ** 2, 2 * v[:, 0] * v[:, 1]]).T.astype("f")
    costs = np.full(len(xy[0]), np.inf)
    costs[width] = 0
    ix = np.arange(len(costs))
    inds = ix[:, None] - slopes[None]
    active = (inds >= 0) & (inds < len(ix))
    look = np.clip(inds, 0, len(ix) - 1)
    orient = np.linalg.norm(g, axis=-1)
    length = length / step
    path = []
    prev = np.zeros(len(ix))
    for j in range(1, len(xy)):
        turn = orient[j, :, None] - g[j] @ normal.T
        c = (1.0 - density * p[j, :, None] + scale * turn) * length[None]
        if bend:
            c += bend * (prev[look] - slopes[None, :]) ** 2
        score = costs[look] + c
        score[~active] = np.inf
        index = np.argmin(score, axis=1)
        prev = slopes[index]
        costs = score[ix, index]
        path.append(prev)
    pos = width
    trail = [pos]
    for row in reversed(path):
        pos -= row[pos]
        trail.append(pos)
    if pos != width:
        raise ValueError("Check path recovery")
    q = xy[np.arange(len(xy)), trail[::-1]]
    out = ndi.gaussian_filter1d(q, 1.0, axis=0)
    out[[0, -1]] = q[[0, -1]]
    return out


def fair(q, knots, k, radius=2.0):
    # Preserve the physical points by spread corrections rather than isolated replacements.
    target = q[k, knots]
    p = ndi.gaussian_filter(q, (0.78, radius, 0), mode="nearest")
    span = max(2.6, radius * 1.6)
    d = np.arange(q.shape[1])[:, None] - knots[None]
    weight = np.exp(-0.5 * (d / span) ** 2)
    value = np.linalg.solve(weight[knots], target - p[k, knots])
    drift = weight @ value
    a = np.exp(-0.5 * ((np.arange(len(q)) - k) / 4) ** 2)
    p += a[:, None, None] * drift[None]
    return p


def field(w, vel, row):
    image, tensor = average(w, vel, row)
    return ribbon((image, tensor), 7), image


def connect(charts, marks, polarity=1):
    """One graph in each segment's local chord coordinates."""
    parts = []
    F, img = charts
    for a, b in zip(marks, marks[1:]):
        if np.linalg.norm(b - a) < 1:
            raise ValueError("Adjacent marks must be at least one voxel apart")
        parts.append(search(prepare(F, img, a, b, polarity=polarity)))
    g, knots = folio.connect([parts, parts], 2)
    return g[0], knots


def finish(w, vel, xy, row, first, knots, *, smooth=True):
    q = carry.transport(first, vel, row, len(w.zs))
    fitted, side = carry.refine(w, q, row, knots)
    if smooth:
        fitted = fair(fitted, knots, row)
    if not carry.usable(w, q).all() or not carry.usable(w, fitted).all():
        raise ValueError("Trace reaches the box margin. Enlarge the XY box or reduce the Z span.")
    grid = folio.global_grid(w, fitted)
    report = dict(
        **folio.inspect(grid),
        **carry.check_rows(grid),
        guide_row=row,
        guide_columns=knots.tolist(),
        contrast_direction=int(side),
        max_mark_error=float(abs(grid[row, knots, :2] - xy).max())
    )
    return grid, report


def reconstruct(raw, xyz, span, box, polarity=1):
    if xyz.ndim != 2 or xyz.shape[1] != 3 or len(xyz) < 2 or not np.isfinite(xyz).all():
        raise ValueError("Provide at least two finite XYZ marks")
    if span[0] % 4 or span[1] % 4 or span[1] <= span[0]:
        raise ValueError("Use an increasing Z range with both ends divisible by four")
    zs = np.arange(span[0], span[1] + 1, 4)
    if np.ptp(xyz[:, 2]) or xyz[0, 2] not in zs:
        raise ValueError("Mark one XY plane at a Z site in the range")
    if polarity not in (1, -1):
        raise ValueError("Choose one side for the entire contour")
    row = int(np.where(zs == xyz[0, 2])[0][0])
    xy = xyz[:, :2]
    w = folio.Window(raw, xy[None], zs, box)
    vel = carry.motion(w)
    first, knots = connect(field(w, vel, row), xy - w.lo, polarity)
    grid, info = finish(w, vel, xy, row, first, knots)
    info.update(bright_side="left" if polarity == 1 else "right")
    return grid, info


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("marks", type=Path, help="Ordered X,Y,Z on a single plane, no header")
    p.add_argument("output", type=Path)
    p.add_argument("--range-z", nargs=2, type=int, required=True, metavar=("LOW", "HIGH"))
    p.add_argument("--xy-box", nargs=4, type=int, required=True, metavar=("X0", "Y0", "X1", "Y1"))
    p.add_argument(
        "--bright-side",
        choices=("left", "right"),
        default="left",
        help="As you follow the marks, with +Y displayed down",
    )
    p.add_argument("--volume-id")
    a = p.parse_args()
    if a.output.exists():
        p.error("Use a new folder")
    cv2.setNumThreads(1)
    xyz = np.loadtxt(a.marks, delimiter=",", ndmin=2)
    q, info = reconstruct(
        source(a.scan), xyz, a.range_z, a.xy_box, 1 if a.bright_side == "left" else -1
    )
    print(json.dumps(info, allow_nan=False))
    if info["contact_pairs"] or info["opposing_triangles"] or info["opposing_neighbors"]:
        print("Review required. The surface has local orientation or contact warnings.")
    folio.export(a.output, q, a.volume_id, info)


if __name__ == "__main__":
    main()
