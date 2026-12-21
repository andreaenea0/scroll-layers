"""Transport one XY trace through a shared 3D CT motion field."""

import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from . import folio


def estimate(tensor):
    """Solve local normal equations at decreasing radii, carrying a velocity prior."""
    prior = np.zeros((*tensor.shape[:2], 2), "f")
    for radius, weight in [
        (10, 0.012),
        (5, 0.16 * 0.42),
        (2.4, 0.16 * 0.66),
        (1.0, 0.16),
        (0.55, 0.16),
    ]:
        avg = cv2.GaussianBlur(tensor, (0, 0), radius, borderType=cv2.BORDER_REPLICATE)
        xx, yy, xy, xz, yz = np.moveaxis(avg, -1, 0)
        xx = xx + weight
        yy = yy + weight
        b = -xz + prior[..., 0] * weight
        c = -yz + prior[..., 1] * weight
        den = np.maximum(xx * yy - xy**2, weight**2)
        prior = np.stack([(yy * b - xy * c) / den, (xx * c - xy * b) / den], -1)
        np.clip(prior, -1.7, 1.7, out=prior)
    return prior


def motion(window, field=None):
    """XY velocity per voxel of Z. Output spacing is 4 along Z, 12 in XY."""
    if field is None:
        field = folio.field(window)
    h, w = (np.array(field.shape[1:3]) + 2) // 3
    vel = np.empty((len(field), h, w, 2), "f")
    for i, layer in enumerate(field):
        x = cv2.copyMakeBorder(
            layer, 0, 3 * h - layer.shape[0], 0, 3 * w - layer.shape[1], cv2.BORDER_REPLICATE
        )
        small = cv2.resize(x, (int(w), int(h)), interpolation=cv2.INTER_AREA)
        u = (small.astype("f")[..., [0, 1, 3, 4, 5]] - 127) / 125
        vel[i] = estimate(u)
    return ndi.gaussian_filter1d(vel, sigma=1.5, axis=0, mode="nearest")


def interpolate(velocity, p, z):
    k = int(np.floor(z))
    t = z - k
    addr = (p / 12 - 0.5).astype("f")[:, None, :]

    def at(index):
        return cv2.remap(
            velocity[index], addr, None, cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE
        )[:, 0]

    return (1 - t) * at(k) + t * at(k + 1)


def redistribute(curve):
    """Relax toward equal arclength by walking along the transported polyline."""
    dist = folio.arclen(curve)
    target = dist + 0.45 * (np.linspace(0, dist[-1], len(curve)) - dist)
    return np.stack([np.interp(target, dist, x) for x in curve.T], -1)


def transport(initial, velocity, row, height):
    q = np.empty((height, len(initial), 2), "f")
    q[row] = initial
    # The velocity array includes a 32-voxel margin at either end.
    for sign in (-1, 1):
        for i in range(row, 0 if sign == -1 else height - 1, sign):
            at = i + 7.5
            v = interpolate(velocity, q[i], at)
            half = q[i] + (2 * sign) * v
            step = interpolate(velocity, half, at + 0.5 * sign)
            q[i + sign] = redistribute(q[i] + (4 * sign) * step)
    return q


def crossings(curve, eps=1.0e-6):
    """Nonadjacent XY segment intersections and contacts on one polyline."""
    p = curve[:, :2].astype(float)
    e = p[1:] - p[:-1]
    center = p[:-1] + 0.5 * e
    radius = np.linalg.norm(e, axis=1) * 0.5
    i, j = cKDTree(center).query_pairs(2 * radius.max() + eps, output_type="ndarray").T
    keep = (abs(i - j) > 1) & (
        np.sum((center[j] - center[i]) ** 2, 1) <= (radius[j] + radius[i] + eps) ** 2
    )
    if not keep.any():
        return np.empty((0, 2), "i")
    i = i[keep]
    j = j[keep]
    a = p[i]
    b = p[j]
    u = e[i]
    v = e[j]

    def cross(a, b):
        return a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]

    def both(x, y):
        return (np.minimum(x, y) <= eps) & (np.maximum(x, y) >= -eps)

    m = both(cross(u, b - a), cross(u, b + v - a)) & both(cross(v, a - b), cross(v, a + u - b))
    m &= np.all(2 * np.abs(center[j] - center[i]) <= np.abs(u) + np.abs(v) + eps, axis=1)
    return np.stack([i[m], j[m]], 1)


def limit_contact(raw, adjusted):
    """Taper a proposed displacement locally wherever it creates a contact."""
    weight = np.ones(raw.shape[:2], "f")
    for step in range(7):
        candidate = raw + (adjusted - raw) * weight[..., None]
        touch = np.zeros(raw.shape[:2], bool)
        for i, curve in enumerate(candidate):
            j = crossings(curve).ravel()
            touch[i, j] = touch[i, j + 1] = True
        if not touch.any() or step == 6:
            break
        d = ndi.distance_transform_edt(~touch, sampling=(2.0, 1.0))
        weight *= 1.0 - np.exp(-0.5 * (d / (6 + step)) ** 2)
    return candidate


def check_rows(grid, substeps=4):
    """Check all requested parallel slices under a bilinear grid interpretation."""
    rows = []
    count = 0
    for i in range(len(grid)):
        for k in range(substeps if i + 1 < len(grid) else 1):
            t = k / substeps
            r = grid[i] if not k else (1 - t) * grid[i] + t * grid[i + 1]
            pairs = crossings(r)
            if len(pairs):
                rows.append(float(r[0, 2]))
                count += len(pairs)
    return dict(slices=1 + substeps * (len(grid) - 1), contact_slices=rows, contact_pairs=count)


def seed(window, xy, row):
    pieces, err = folio.segments(window.edge(window.zs[row]), xy - window.lo)
    initial, pins = folio.connect([pieces] * 2, 2)
    return initial[0], pins, err


def refine(window, q, row, pins):
    moved, sign = folio.phase(window, q, pins, at=row)
    moved = limit_contact(q, moved)
    moved = ndi.gaussian_filter(moved, [0.7, 1.0, 0])
    moved[row, pins] = q[row, pins]
    final = limit_contact(q, moved)
    final[row, pins] = q[row, pins]
    return final, sign


def usable(window, q):
    dims = window.hi - window.lo
    return np.isfinite(q).all(-1) & (q >= 16).all(-1) & (q < dims - 16).all(-1)


def reconstruct(raw, xyz, span, box):
    if xyz.ndim != 2 or xyz.shape[1] != 3 or len(xyz) < 4 or not np.isfinite(xyz).all():
        raise ValueError("Provide at least four finite XYZ marks")
    if np.any(np.linalg.norm(np.diff(xyz[:, :2], axis=0), axis=-1) < 1):
        raise ValueError("Adjacent marks must be at least one voxel apart")
    if span[0] % 4 or span[1] % 4 or span[1] <= span[0]:
        raise ValueError("Increasing Z range with both ends divisible by 4 required")
    zs = np.arange(span[0], span[1] + 1, 4)
    if np.ptp(xyz[:, 2]) or xyz[0, 2] not in zs:
        raise ValueError("Mark one XY plane at a Z site in the range")
    row = int(np.where(zs == xyz[0, 2])[0][0])
    w = folio.Window(raw, xyz[None, :, :2], zs, box)
    first, knots, miss = seed(w, xyz[:, :2], row)
    initial = transport(first, motion(w), row, len(zs))
    fitted, side = refine(w, initial, row, knots)
    if not usable(w, initial).all() or not usable(w, fitted).all():
        raise ValueError("Trace reaches the box margin. Enlarge the XY box or reduce the Z span.")
    grid = folio.global_grid(w, fitted)
    report = dict(
        **folio.inspect(grid),
        **check_rows(grid),
        guide_row=row,
        guide_columns=knots.tolist(),
        contrast_direction=int(side),
        review_arcs=np.where(miss > 32)[0].tolist(),
        max_mark_error=float(abs(grid[row, knots] - xyz).max())
    )
    return grid, report


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("marks", type=Path, help="Ordered X,Y,Z rows on a single plane, no header")
    p.add_argument("output", type=Path)
    p.add_argument("--range-z", nargs=2, type=int, required=True, metavar=("LOW", "HIGH"))
    p.add_argument("--xy-box", type=int, nargs=4, required=True, metavar=("X0", "Y0", "X1", "Y1"))
    p.add_argument("--volume-id")
    args = p.parse_args()
    if args.output.exists():
        p.error("Use a new folder for the review surface")
    cv2.setNumThreads(1)
    xyz = np.loadtxt(args.marks, delimiter=",", ndmin=2)
    grid, report = reconstruct(source(args.scan), xyz, args.range_z, args.xy_box)
    print(json.dumps(report, allow_nan=False))
    if report["contact_pairs"] or report["opposing_triangles"] or report["opposing_neighbors"]:
        print("Review required. The surface has local orientation or contact warnings.")
    folio.export(args.output, grid, args.volume_id, report)


if __name__ == "__main__":
    main()
