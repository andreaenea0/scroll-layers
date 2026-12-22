# SPDX-License-Identifier: MIT
"""Trace a clockwise spiral from two XYZ marks using a CT-derived axis and pitch."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi

from recto.winding import turn, turn_mid, folio, geodesic, carry


def sample(charts, stride, minimum):
    field, image = charts
    y, x = np.indices(image[::stride, ::stride].shape) * stride
    valid = image[y, x] > minimum
    pts = np.column_stack([x[valid], y[valid]])
    g = field[y[valid], x[valid]]
    a = 0.5 * np.arctan2(g[:, 1], g[:, 0])
    tangent = np.column_stack([np.cos(a), np.sin(a)])
    return pts, tangent, np.hypot(*g.T)


def center(charts):
    # Intersect local normals. Downweight distant points to limit angular bias.
    pts, t, conf = sample(charts, 8, 30)
    if len(pts) < 20:
        raise ValueError("Insufficient CT support for an axis")
    b = (t * pts).sum(1)

    def estimate(w):
        c, _, rank, _ = np.linalg.lstsq(t * w[:, None], b * w, rcond=None)
        if rank != 2:
            raise ValueError("Missing orientation diversity")
        return c

    c = estimate(conf)
    for _ in range(10):
        c = estimate(conf / np.sqrt(40**2 + ((pts - c) ** 2).sum(1)))
    if not np.all((c > 0) & (c < np.array(charts[1].shape[::-1]))):
        raise ValueError("The estimated winding axis lies outside the CT window")
    return c


def spacing(charts):
    # Median dominant wavelength on 145-voxel profiles normal to the layers.
    pts, t, conf = sample(charts, 24, 50)
    n = t[:, ::-1] * [1, -1]
    d = np.arange(-72, 73)
    valid = []
    for lo in range(0, len(pts), 8192):
        i = slice(lo, lo + 8192)
        xy = pts[i, None] + n[i, None] * d[:, None]
        data = cv2.remap(charts[1], xy.astype("f"), None, cv2.INTER_LINEAR)
        good = (data.min(1) > 10) & (conf[i] > 0.5)
        if good.any():
            valid.append(data[good])
    if not valid:
        raise ValueError("No complete CT profiles for the normal spacing")
    rows = np.concatenate(valid)
    h = rows - ndi.gaussian_filter1d(rows, 10, axis=1)
    z = abs(np.fft.rfft(h, 256))
    return float(np.median(256 / (7 + z[:, 7:26].argmax(1))))


def polar_grid(charts, ends, c, radii, turns, rays, side):
    # Align angular bins to a fixed world direction across all hypotheses.
    v = ends - c
    theta = np.arctan2(v[:, 1], v[:, 0])
    step = 2 * np.pi / rays
    a = np.rint(theta / step) * step
    points = c + np.column_stack([np.cos(a), np.sin(a)]) * np.linalg.norm(v, axis=1)[:, None]
    p = turn.Spiral(charts, points, c, radii, turns, rays, side)
    p.ends = ends
    return p


def endpoints(charts, ends, c):
    field = cv2.remap(charts[0], ends[:, None].astype("f"), None, cv2.INTER_LINEAR)[:, 0]
    a = 0.5 * np.arctan2(field[:, 1], field[:, 0])
    n = np.column_stack([np.sin(a), -np.cos(a)])
    dot = (folio.unit(ends - c) * n).sum(1)
    return n * np.where(dot >= 0, 1, -1)[:, None], abs(dot)


def projection(p, rows, path):
    f = p.direction[rows, path[rows] - p.radius[0]]
    return np.clip(np.sqrt((1 - f[:, 0] / (0.001 + np.linalg.norm(f, axis=1))) / 2), 0.2, 1)


def energy(p, r):
    # Recompute the integrated polar objective, including the arriving slope.
    d = np.diff(r).astype(float)
    y = p.step * (r[:-1] + r[1:]) / 2
    length = np.hypot(d, y)
    ix = np.arange(1, len(r)), r[1:] - p.radius[0]
    u, v = p.direction[ix].T
    align = np.hypot(u, v) - (u * (d * d - y * y) + v * (2 * d * y)) / length**2
    step = (1 - 0.9 * p.strength[ix] + 14 * align) * (0.1 * length + 1.8)
    old = np.r_[0, d[:-1]]
    dot = (old * d + y * y) / (np.hypot(old, y) * length)
    return float((step + 9 * (1 - dot)).sum())


def candidate(p, pitch, side, shift):
    q, metrics = p.trace(pitch, length=0.1)
    r = np.rint(np.linalg.norm(q - p.center, axis=1)).astype(int)
    a = np.arange(len(q) - p.rays)
    b = a + p.rays
    offset = (r[a] - r[b]) * (projection(p, a, r) + projection(p, b, r)) / 2
    error = float(np.mean(abs(offset / pitch - 1)))
    strength = float(p.strength[np.arange(len(r)), r - p.radius[0]].mean())
    info = dict(**metrics, side=side, pitch=pitch, strength=strength,
                spacing_error=error, offset=shift, energy=energy(p, r))
    info["score"] = float(strength - 0.3 * error - 0.01 * np.linalg.norm(shift) / abs(pitch))
    return info, q


def trace(charts, ends, turns=1, rays=1024):
    c = center(charts)
    pitch = spacing(charts)
    h, w = charts[1].shape
    corners = np.array([[0, 0], [w, 0], [w, h], [0, h]])
    radii = (max(4, min(h, w) // 16), int(np.ceil(np.max(np.linalg.norm(corners - c, axis=1)))))
    n, dot = endpoints(charts, ends, c)
    trials, errors = [], []

    def add(p, signed_pitch, side, shift):
        try:
            trials.append(candidate(p, signed_pitch, side, shift))
        except ValueError as exc:
            errors.append(str(exc))

    for side in [1, -1]:
        p = polar_grid(charts, ends, c, radii, turns, rays, side)
        for sign in [1, -1]:
            add(p, sign * pitch, side, [0.0, 0.0])
    if not trials:
        raise ValueError("No feasible CT winding")
    # Select both signs by integrated cost. A long detour can have a high mean contrast.
    top = min(trials, key=lambda x: x[0]["energy"])[0]
    side, signed = top["side"], top["pitch"]
    # At oblique ends a small normal error moves the next turn far along the ray.
    # Test symmetric alternatives and restore the supplied marks during transport.
    for k in range(2):
        if dot[k] > 0.65:
            continue
        for direction in [-1, 1]:
            shift = np.zeros(2)
            shift[k] = direction * pitch * 0.45
            moved = ends + n * shift[:, None]
            try:
                p = polar_grid(charts, moved, c, radii, turns, rays, side)
            except ValueError as exc:
                errors.append(str(exc))
                continue
            add(p, signed, side, shift.tolist())

    def rank(x):
        info = x[0]
        other = info["side"] != side or info["pitch"] != signed
        return (other, info["order_warnings"], -info["score"])

    trials.sort(key=rank)
    info, q = trials[0]
    return q, dict(**info, alternatives=[x for x, _ in trials[1:]], skipped=errors,
                   radii=list(radii)), c


def align(scan, raw, rows, cols, side):
    # Use the contrast direction selected over the whole contour.
    prof, n = scan.profiles(raw)
    mid = prof.shape[2] // 2
    v = ndi.gaussian_filter1d(prof, 0.9, axis=2)
    offsets = np.arange(-6, 7)
    a = mid + offsets
    contrast = v[..., a] - v[..., a - 5 * side]
    local = ndi.gaussian_filter(contrast, (8, 8, 0))
    prior = offsets.astype("f")
    scores = local / 6.0 - 0.5 * (prior / 3.0) ** 2
    prob = np.exp(scores - scores.max(-1, keepdims=True))
    shift = (prob @ prior) / prob.sum(2)
    grid = np.ones(raw.shape[:2], bool)
    grid[rows, cols] = False
    shift *= 1.0 - np.exp(-0.5 * (ndi.distance_transform_edt(grid) / 4) ** 2)
    moved = (raw + shift[..., None] * n).astype("f")
    moved = carry.limit_contact(raw, moved)
    moved = ndi.gaussian_filter(moved, [0.7, 1.0, 0])
    moved[rows, cols] = raw[rows, cols]
    return carry.limit_contact(raw, moved)


def finish(w, velocity, xyz, rows, ends, c, turns, q, info):
    mid = len(w.zs) // 2
    marks = xyz[:, :2] - w.lo
    n = max(2, round(folio.arclen(q)[-1] / 4))
    cols = np.array([0, n])
    trace = folio.uniform(q, np.linspace(0, 1, n + 1))
    first = ndi.gaussian_filter1d(trace, 1, axis=0, mode="nearest").astype("f")
    spread = np.exp(-0.5 * ((np.arange(n + 1)[:, None] - cols) / 3.2) ** 2)
    blend = spread @ np.linalg.inv(spread[cols])
    first += blend @ (ends - first[cols])
    first[cols] = ends
    raw = carry.transport(first, velocity, mid, len(w.zs))
    error = np.linalg.norm(raw[rows, cols] - marks, axis=1)
    raw = turn_mid.restore(raw, rows, cols, marks)
    fitted = align(w, raw, rows, cols, info["side"])
    fitted = ndi.gaussian_filter(fitted, (0.78, 2.0, 0), mode="nearest")
    fitted += blend @ (raw[:, cols] - fitted[:, cols])
    fitted[rows, cols] = marks
    if not carry.usable(w, raw).all() or not carry.usable(w, fitted).all():
        raise ValueError("Trace reaches the box margin")
    grid = folio.global_grid(w, fitted)
    return grid, dict(
        **info, **folio.inspect(grid), **carry.check_rows(grid),
        full_turns=turns, center=(c + w.lo).tolist(), solve_z=int(w.zs[mid]),
        mark_rows=rows.tolist(), mark_columns=cols.tolist(), contrast_direction=-info["side"],
        round_trip=error.tolist(), max_mark_error=float(abs(grid[rows, cols] - xyz).max()),
    )


def fit(w, velocity, charts, xyz, turns=1, rays=1024):
    rows = np.searchsorted(w.zs, xyz[:, 2])
    if (rows >= len(w.zs)).any() or not np.array_equal(w.zs[rows], xyz[:, 2]):
        raise ValueError("Both endpoints must lie on the Z lattice")
    ends = turn_mid.project(velocity, xyz[:, :2] - w.lo, rows, len(w.zs) // 2)
    q, info, c = trace(charts, ends, turns, rays)
    return finish(w, velocity, xyz, rows, ends, c, turns, q, info)


def reconstruct(raw, xyz, span, box, turns=1, rays=1024):
    if xyz.shape != (2, 3) or not np.isfinite(xyz).all():
        raise ValueError("Two finite XYZ points required")
    if span[0] % 4 or span[1] % 4 or span[1] <= span[0]:
        raise ValueError("Use an increasing Z range with both ends divisible by four")
    zs = np.arange(span[0], span[1] + 1, 4)
    if not np.isin(xyz[:, 2], zs).all():
        raise ValueError("Both marks must lie on the Z lattice")
    w = folio.Window(raw, xyz[None, :, :2], zs, box)
    vel = carry.motion(w)
    charts = geodesic.field(w, vel, len(zs) // 2)
    return fit(w, vel, charts, xyz, turns, rays)


def main():
    from recto.winding.ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("marks", type=Path, help="Two native X,Y,Z rows without header")
    p.add_argument("output", type=Path)
    p.add_argument("--range-z", nargs=2, type=int, required=True, metavar=("LOW", "HIGH"))
    p.add_argument("--xy-box", nargs=4, type=int, required=True, metavar=("X0", "Y0", "X1", "Y1"))
    p.add_argument("--turns", type=int, default=1, help="Whole revolutions before the final partial turn")
    p.add_argument("--rays", type=int, default=1024)
    p.add_argument("--volume-id")
    a = p.parse_args()
    if a.output.exists() or a.output.resolve().is_relative_to(a.scan.resolve()):
        p.error("Use a new folder outside the scan")
    cv2.setNumThreads(1)
    xyz = np.loadtxt(a.marks, delimiter=",", ndmin=2)
    q, info = reconstruct(source(a.scan), xyz, a.range_z, a.xy_box, a.turns, a.rays)
    print(json.dumps(info, allow_nan=False))
    if any(info[k] for k in ("contact_pairs", "opposing_triangles", "opposing_neighbors", "order_warnings")):
        p.error("Review winding order, local orientation and contacts. Check both marks.")
    folio.export(a.output, q, a.volume_id, info)


if __name__ == "__main__":
    main()
