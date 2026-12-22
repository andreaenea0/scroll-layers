# SPDX-License-Identifier: MIT
"""Project two independent end marks to the middle of the CT window before tracing."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi

from . import carry, folio, geodesic, turn


def project(velocity, xy, rows, middle):
    """Move each point with its local CT velocity. Preserve the endpoint identity."""
    result = []
    for point, row in zip(xy, rows, strict=True):
        u = point[None].astype("f")
        step = 1 if middle > row else -1
        for i in range(row, middle, step):
            v = carry.interpolate(velocity, u, i + 7.5)
            v = carry.interpolate(velocity, u + 2 * step * v, i + 7.5 + 0.5 * step)
            u = u + 4 * step * v
        result.append(u[0])
    return np.stack(result)


def restore(q, rows, cols, xy):
    """Distribute any residual endpoint error over the local patch."""
    i, j = np.indices(q.shape[:2], dtype="f")
    dr = (i[..., None] - rows) / 4
    dc = (j[..., None] - cols) / 3.2
    weight = np.exp(-0.5 * (dr**2 + dc**2))
    changes = np.linalg.solve(weight[rows, cols], xy - q[rows, cols])
    q += weight @ changes
    q[rows, cols] = xy
    return q


def fit(w, velocity, charts, xyz, center, radii, pitch, turns=1, rays=1024, side=1):
    rows = np.searchsorted(w.zs, xyz[:, 2])
    if (rows >= len(w.zs)).any() or not np.array_equal(w.zs[rows], xyz[:, 2]):
        raise ValueError("Both endpoints must lie on the Z lattice")
    mid = len(w.zs) // 2
    marks = xyz[:, :2] - w.lo
    ends = project(velocity, marks, rows, mid)
    polar = turn.Spiral(charts, ends, np.asarray(center) - w.lo, radii, turns, rays, side)
    q, metrics = polar.trace(pitch)
    return finish(w, velocity, xyz, rows, ends, center, pitch, turns, q, metrics)


def finish(w, velocity, xyz, rows, ends, center, pitch, turns, q, metrics):
    """Transport a central contour, restore both marks and check the whole strip."""
    mid = len(w.zs) // 2
    marks = xyz[:, :2] - w.lo
    n = max(2, round(folio.arclen(q)[-1] / 4))
    cols = np.array([0, n])
    trace = folio.uniform(q, np.linspace(0, 1, n + 1))
    first = ndi.gaussian_filter1d(trace, 1, axis=0, mode="nearest").astype("f")
    first[cols] = ends
    raw = carry.transport(first, velocity, mid, len(w.zs))
    error = np.linalg.norm(raw[rows, cols] - marks, axis=1)
    raw = restore(raw, rows, cols, marks)
    fitted, contrast = carry.refine(w, raw, rows, cols)
    fitted = ndi.gaussian_filter(fitted, (0.78, 2.0, 0), mode="nearest")
    # Preserve the endpoint trajectories through boundary smoothing.
    spread = np.exp(-0.5 * ((np.arange(n + 1)[:, None] - cols) / 3.2) ** 2)
    blend = spread @ np.linalg.inv(spread[cols])
    fitted += blend @ (raw[:, cols] - fitted[:, cols])
    fitted[rows, cols] = marks
    if not carry.usable(w, raw).all() or not carry.usable(w, fitted).all():
        raise ValueError("Trace reaches the box margin")
    grid = folio.global_grid(w, fitted)
    return grid, dict(
        **metrics, **folio.inspect(grid), **carry.check_rows(grid),
        full_turns=turns, pitch=pitch, center=np.asarray(center).tolist(),
        solve_z=int(w.zs[mid]), mark_rows=rows.tolist(), mark_columns=cols.tolist(),
        contrast_direction=int(contrast), round_trip=error.tolist(),
        max_mark_error=float(abs(grid[rows, cols] - xyz).max()),
    )


def reconstruct(raw, xyz, span, box, center, radii, pitch, turns=1, rays=1024, side=1):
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
    return fit(w, vel, charts, xyz, center, radii, pitch, turns, rays, side)


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("marks", type=Path, help="Two X,Y,Z rows without header")
    p.add_argument("output", type=Path)
    p.add_argument("--range-z", nargs=2, type=int, required=True, metavar=("LOW", "HIGH"))
    p.add_argument("--xy-box", nargs=4, type=int, required=True, metavar=("X0", "Y0", "X1", "Y1"))
    p.add_argument("--center", nargs=2, type=float, required=True, metavar=("X", "Y"))
    p.add_argument("--radii", nargs=2, type=int, required=True, metavar=("LOW", "HIGH"))
    p.add_argument("--pitch", type=float, required=True, help="Signed normal layer spacing in voxels")
    p.add_argument("--turns", type=int, default=1, help="Full revolutions plus the remaining angle")
    p.add_argument("--rays", type=int, default=1024)
    p.add_argument("--bright-side", choices=("left", "right"), default="left")
    p.add_argument("--volume-id")
    a = p.parse_args()
    if a.output.exists():
        p.error("Use a new folder")
    cv2.setNumThreads(1)
    xyz = np.loadtxt(a.marks, delimiter=",", ndmin=2)
    q, info = reconstruct(
        source(a.scan), xyz, a.range_z, a.xy_box, a.center, a.radii, a.pitch, a.turns,
        a.rays, 1 if a.bright_side == "left" else -1
    )
    print(json.dumps(info, allow_nan=False))
    if any(info[k] for k in ("contact_pairs", "opposing_triangles", "opposing_neighbors", "order_warnings")):
        print("Review required. Check winding order, local orientations and contacts.")
    folio.export(a.output, q, a.volume_id, info)


if __name__ == "__main__":
    main()
