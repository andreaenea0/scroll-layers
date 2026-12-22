# SPDX-License-Identifier: MIT
"""Estimate the center, search radii and signed pitch of a turn from two end marks."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi

from . import turn, turn_mid, folio, geodesic, carry


def profiles(charts, ends):
    """Observe signed edge transitions along each mark's outward CT normal."""
    field, image = charts
    center = ends.mean(0)
    radial = ends - center
    scale = np.linalg.norm(ends[1] - ends[0])
    if not scale >= 128:
        raise ValueError("Use widely separated opposite end marks")
    radial = radial / (scale / 2)
    doubled = cv2.remap(field, ends[:, None].astype("f"), None, cv2.INTER_LINEAR)[:, 0]
    a = 0.5 * np.arctan2(doubled[:, 1], doubled[:, 0])
    normal = np.column_stack([np.sin(a), -np.cos(a)])
    normal *= np.where(np.sum(normal * radial, 1) < 0, -1, 1)[:, None]
    tangent = normal[:, ::-1] * [1, -1]
    d = np.arange(-52, 53)
    gradients = []
    for p, n, t in zip(ends, normal, tangent):
        xy = p + n * d[:, None] + t * np.arange(-8, 9)[:, None, None]
        ct = cv2.remap(image, xy.astype("f"), None, cv2.INTER_LINEAR)
        gradients.append(ndi.gaussian_filter1d(ct.mean(0), 1.3, order=1))
    return center, (round(scale * 0.06), round(scale * 1.25)), d, np.stack(gradients)


def spacing(d, gradient, sign):
    """Spacing to the adjacent bright edge in the hypothesized winding direction."""
    pitches = []
    for g, direction in zip(gradient, (-sign, sign)):
        first = int(np.argmax(np.where(abs(d) <= 5, g, -np.inf)))
        distance = direction * (d - d[first])
        peaks = (g == ndi.maximum_filter1d(g, 7)) & (distance >= 10) & (distance <= 42)
        if g[first] <= 0 or not peaks.any():
            raise ValueError("No matching edge at a marked end")
        score = np.where(peaks, g, -np.inf)
        strong = peaks & (g >= max(0.35 * g[first], 0.6 * score.max()))
        if not strong.any():
            raise ValueError("Insufficient contrast at adjacent edge")
        pitches.append(int(distance[strong].min()))
    return sign * float(np.mean(pitches)), pitches


def trace(charts, ends, turns=1, rays=1024):
    """Test both winding directions and both edge polarities on the whole contour."""
    center, radii, d, g = profiles(charts, ends)
    trials = []
    skipped = []
    for side in (1, -1):
        polar = turn.Spiral(charts, ends, center, radii, turns, rays, side)
        for sign in (1, -1):
            try:
                pitch, edges = spacing(d, g * side, sign)
                q, info = polar.trace(pitch)
            except ValueError as exc:
                skipped.append(dict(side=side, sign=sign, message=str(exc)))
                continue
            r = np.rint(np.linalg.norm(q - center, axis=1)).astype(int)
            score = polar.strength[np.arange(len(r)), r - radii[0]]
            info.update(edge_pitch=edges, pitch=pitch, side=side, strength=float(score.mean()))
            trials.append((info, q))
    if not trials:
        raise ValueError("No joint winding and edge hypothesis")
    # Prefer ordered contours. Use whole-path CT evidence to break ties.
    trials.sort(key=lambda t: (t[0]["order_warnings"], -t[0]["strength"]))
    info, q = trials[0]
    return q, dict(**info, alternatives=[x for x, _ in trials[1:]], skipped=skipped,
                   radii=list(radii)), center


def fit(w, velocity, charts, xyz, turns=1, rays=1024):
    rows = np.searchsorted(w.zs, xyz[:, 2])
    if (rows >= len(w.zs)).any() or not np.array_equal(w.zs[rows], xyz[:, 2]):
        raise ValueError("Both endpoints must lie on the Z lattice")
    mid = len(w.zs) // 2
    marks = xyz[:, :2] - w.lo
    ends = turn_mid.project(velocity, marks, rows, mid)
    q, metrics, center = trace(charts, ends, turns, rays)
    pitch = metrics.pop("pitch")
    return turn_mid.finish(w, velocity, xyz, rows, ends, center + w.lo, pitch, turns, q, metrics)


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
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("marks", type=Path, help="Two native X,Y,Z rows without header")
    p.add_argument("output", type=Path)
    p.add_argument("--range-z", nargs=2, type=int, required=True, metavar=("LOW", "HIGH"))
    p.add_argument("--xy-box", nargs=4, type=int, required=True, metavar=("X0", "Y0", "X1", "Y1"))
    p.add_argument("--turns", type=int, default=1, help="Whole revolutions, followed by half a turn")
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
        p.error("Review winding order and contacts. Check both marks or provide an explicit center.")
    folio.export(a.output, q, a.volume_id, info)


if __name__ == "__main__":
    main()
