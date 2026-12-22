# SPDX-License-Identifier: MIT
"""Trace a spiral through two marked ends in one native XY section.

The guide must progress in increasing angle (clockwise with Y down).
Use positive pitch for an inward winding and negative for outward.
The angular origin is the first mark, the last follows at least one full turn later.
"""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi

from . import carry, folio, geodesic


class Spiral:
    def __init__(self, charts, ends, center, radii, turns=1, rays=1024, side=1):
        chart, image = charts
        self.center = center = np.asarray(center, dtype=float)
        self.ends = ends = np.asarray(ends, dtype=float)
        self.rays = rays
        low, high = radii
        if turns < 1 or rays < 64 or side not in (1, -1) or not 1 <= low < high:
            raise ValueError("Check turns, ray count, side and radius limits")
        delta = ends - center
        a, b = np.mod(np.arctan2(delta[:, 1], delta[:, 0]), 2 * np.pi)
        self.step = 2 * np.pi / rays
        size = turns * rays + round(((b - a) % (2 * np.pi)) / self.step) + 1
        if size <= rays + 1:
            raise ValueError("Choose endpoints separated by more than one revolution")
        self.ray = a + np.arange(size) * self.step
        self.unit = np.column_stack([np.cos(self.ray), np.sin(self.ray)])
        self.radius = np.arange(low, high + 1)
        self.pins = np.full(size, -1, dtype=int)
        self.pins[[0, -1]] = np.rint(np.linalg.norm(delta, axis=1))
        if not np.all((self.pins[[0, -1]] >= low) & (self.pins[[0, -1]] <= high)):
            raise ValueError("Both endpoints must be inside the radius limits")

        F, P = [], []
        for i in range(0, size, 360):
            uv = self.unit[i : i + 360].astype("f")
            xy = (center + uv[:, None] * self.radius[None, :, None]).astype("f")
            g, strength = geodesic.reward(xy, chart, image, uv[:, None], polarity=side)
            strength[cv2.remap(image, xy, None, cv2.INTER_LINEAR) < 3] = -3
            # Rotate doubled-angle tangents into the local radial frame.
            x, y = uv.T
            a, b = (x * x - y * y)[:, None], (2 * x * y)[:, None]
            F.append(np.stack([g[..., 0] * a + g[..., 1] * b, g[..., 1] * a - g[..., 0] * b], -1))
            P.append(strength)
        self.direction = np.vstack(F)
        self.strength = np.vstack(P)

    def constraints(self, pitch):
        """Project the normal pitch onto the ray at each endpoint."""
        pins = self.pins.copy()
        if pitch:
            for i, j, sign in ((0, self.rays, -1), (-1, -1 - self.rays, 1)):
                vec = self.direction[i, pins[i] - self.radius[0]]
                cos2 = vec[0] / (0.001 + np.linalg.norm(vec))
                factor = np.clip(np.sqrt((1 - cos2) / 2), 0.15, 1)
                guess = int(pins[i] + sign * round(pitch / factor))
                if not self.radius[0] <= guess <= self.radius[-1]:
                    raise ValueError("Predicted adjacent layer leaves the search window")
                if pins[j] >= 0 and pins[j] != guess:
                    raise ValueError("Predicted constraints coincide. Move one endpoint.")
                pins[j] = guess
        return pins

    def trace(self, pitch=20, jump=38, orient=14.0, reward=0.9, bend=9.0, length=0.5):
        """Approximate minimum cost path with a single arriving slope per state."""
        pins = self.constraints(pitch)
        lo = self.radius[0]
        width = len(self.radius)
        dr = np.arange(-jump, jump + 1, dtype="f")
        idx = np.arange(width)
        k = idx[:, None] - dr.astype(int)
        valid = (k >= 0) & (k < width)
        k = np.clip(k, 0, width - 1)
        h = np.float32(self.step) * (self.radius.astype("f")[:, None] - 0.5 * dr)
        r2, t2 = dr * dr, h * h
        speed = np.sqrt(r2 + t2)
        c2, s2 = (r2 - t2) / (r2 + t2), 2 * h * dr / (r2 + t2)
        factor = length * speed + 2.0 * (1.0 - length)
        cost = np.full(width, np.inf, "f")
        cost[pins[0] - lo] = 0
        prev = np.zeros(width, "f")
        moves = np.zeros((len(pins), width), "i2")
        for i in range(1, len(pins)):
            x, y = self.direction[i].T
            align = np.hypot(x, y)[:, None] - (x[:, None] * c2 + y[:, None] * s2)
            step = 1.0 - reward * self.strength[i, :, None] + orient * align
            old = prev[k]
            dot = (old * dr + t2) / np.maximum(np.sqrt(old * old + t2) * speed, 1e-12)
            total = cost[k] + step * factor + bend * (1.0 - dot)
            total[~valid] = np.inf
            choice = np.argmin(total, axis=1)
            prev = dr[choice]
            cost = total[idx, choice]
            cost[self.strength[i] <= -2] = np.inf
            if pins[i] >= 0:
                cost[self.radius != pins[i]] = np.inf
            moves[i] = prev

        pos = pins[-1] - lo
        if not np.isfinite(cost[pos]):
            raise ValueError("No CT path through all constraints")
        path = np.empty(len(pins), int)
        for i in range(len(pins) - 1, -1, -1):
            path[i] = pos + lo
            pos -= moves[i, pos]
        if not np.array_equal(path[pins >= 0], pins[pins >= 0]):
            raise ValueError("Path did not satisfy guide constraints")
        q = self.center + self.unit * path[:, None]
        q[[0, -1]] = self.ends
        diff = path[:-self.rays] - path[self.rays:]
        return q, dict(
            steps=len(path), inferred_radii=pins[[self.rays, -self.rays - 1]].tolist(),
            low_separation=int(diff.min()), high_separation=int(diff.max()),
            order_warnings=int(np.sum(diff * np.sign(pitch or 1) <= 1)),
        )


def fit(w, velocity, charts, row, xy, center, radii, pitch, turns=1, rays=1024, side=1):
    polar = Spiral(charts, xy - w.lo, center - w.lo, radii, turns, rays, side)
    q, metrics = polar.trace(pitch)
    n = max(2, round(folio.arclen(q)[-1] / 4))
    trace = folio.uniform(q, np.linspace(0, 1, n + 1))
    first = ndi.gaussian_filter1d(trace, 1, axis=0, mode="nearest").astype("f")
    first[[0, -1]] = q[[0, -1]]
    grid, report = geodesic.finish(w, velocity, xy, row, first, np.array([0, n]))
    report.update(metrics, full_turns=turns, pitch=pitch, center=np.asarray(center).tolist())
    return grid, report


def reconstruct(raw, xyz, span, box, center, radii, pitch, turns=1, rays=1024, side=1):
    if xyz.shape != (2, 3) or not np.isfinite(xyz).all() or xyz[0, 2] != xyz[1, 2]:
        raise ValueError("Give two finite XYZ points on the same section")
    if span[0] % 4 or span[1] % 4 or span[1] <= span[0]:
        raise ValueError("Use an increasing Z range with both ends divisible by four")
    zs = np.arange(span[0], span[1] + 1, 4)
    if xyz[0, 2] not in zs:
        raise ValueError("Mark one XY plane at a Z site in the range")
    row = int(np.where(zs == xyz[0, 2])[0][0])
    xy = xyz[:, :2]
    w = folio.Window(raw, xy[None], zs, box)
    vel = carry.motion(w)
    charts = geodesic.field(w, vel, row)
    return fit(w, vel, charts, row, xy, np.asarray(center), radii, pitch, turns, rays, side)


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
