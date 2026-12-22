# SPDX-License-Identifier: MIT
"""Open one connected TIFXYZ across overlapping Ink Hunt crops.

The predictor still sees a single raw cube. These functions are downstream
surface reconstruction. Positions and grid vectors here are in Z,Y,X order.
"""
import argparse
import json
from itertools import product
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from .ink_field import Leaves, cosine_field, principal, unit
from .ink_hunt import observations
from .ink_trace import export


def tile(raw, scores=None, seq=None):
    """Estimate a CT normal lattice and optional ink votes in one 256-cube."""
    if raw.shape != (256,) * 3 or raw.dtype != np.uint8:
        raise ValueError("Provide 256³ native uint8 CT for each tile")
    ax, n = principal(raw, None, pre=1.65, blur=14.0)
    normal = n.reshape(32, 2, 32, 2, 32, 2, 3).mean(axis=(1, 3, 5))
    result = dict(normal=normal, axis=ax[2])
    if scores is not None:
        chart = Leaves(raw, None)
        p, s, _ = observations(chart, chart, scores, seq)
        result.update(point=p.astype("f"), vote=s.astype("f"))
    return result


def weight(x):
    """Give the interior of each tile more influence in overlaps."""
    return np.prod(np.minimum(1, np.minimum(x + 0.5, 255.5 - x) / 64).clip(0, 1), axis=-1)


def frame(m):
    axis = np.linalg.eigh(m.T @ m)[1][:, -1]
    if axis[np.argmax(abs(axis))] < 0:
        axis = -axis
    up = [1, 0, 0] if abs(axis[0]) < 0.95 else [0, 1, 0]
    col = unit(np.cross(axis, up))
    row = unit(np.cross(col, axis))
    return np.stack([row, col, axis])


def only_component(mesh, seed=None):
    """Keep vertices belonging to an edge-connected set of complete quads."""
    ok = np.isfinite(mesh).all(-1)
    faces = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]
    labels, count = ndi.label(faces)
    if not count:
        return np.full_like(mesh, np.nan)
    if seed is None:
        best = np.argmax(np.bincount(labels.ravel())[1:]) + 1
    else:
        i, j = np.clip(np.floor(seed).astype(int), 0, np.array(faces.shape) - 1)
        best = labels[i, j]
        if not best:
            return np.full_like(mesh, np.nan)
    reach = np.zeros_like(ok)
    for i, j in product(range(2), repeat=2):
        reach[i:i + faces.shape[0], j:j + faces.shape[1]] |= labels == best
    return np.where(reach[..., None], mesh, np.nan)


class Span:
    """Shared depth field on a grid with eight native voxels between sites."""

    def __init__(self, origins, records):
        self.origins = np.asarray(origins, dtype=int)
        if self.origins.ndim != 2 or self.origins.shape[1] != 3 or len(self.origins) == 0:
            raise ValueError("Supply at least one tile origin in ZYX")
        self.base = self.origins.min(0)
        self.starts = self.origins - self.base
        if np.any(self.starts % 8) or len(np.unique(self.starts, axis=0)) < len(self.starts):
            raise ValueError("Use distinct tile origins at multiples of eight relative to the first")
        self.size = self.starts.max(0) + 256
        self.center = (self.size - 1) * 0.5
        self.ax = frame(np.asarray([rec["axis"] for rec in records], dtype=float))
        self.shift = 2 * np.ceil(np.abs(self.ax[:2]) @ (self.size / 4))
        shape = tuple(self.size // 8)
        flow = np.zeros((*shape, 3), "f")
        den = np.zeros(shape, "f")
        lattice = np.moveaxis(np.indices((32,) * 3, dtype="f"), 0, -1) * 8 + 3.5
        win = weight(lattice)
        self.points, self.votes = [], []
        for start, rec in zip(self.starts, records, strict=True):
            loc = tuple(slice(i, i + 32) for i in start // 8)
            n = rec["normal"]
            v = np.where((n @ self.ax[2] < 0)[..., None], -n, n)
            flow[loc] += win[..., None] * v
            den[loc] += win
            if len(rec.get("vote", [])):
                self.points.append(start + rec["point"])
                self.votes.append(weight(rec["point"]) * rec["vote"] ** 2)
        # Extrapolate normals for the integration boundary only. Never
        # extrapolate CT, ink, or mesh support into uncovered areas.
        live = den > 0
        if not live.all():
            pos = ndi.distance_transform_edt(~live, return_distances=False, return_indices=True)
            flow[~live] = flow[tuple(pos[:, ~live])]
        normal = unit(flow)
        stretch = np.ones(shape, "f")
        for _ in range(12):
            phi = cosine_field(normal * stretch[..., None], rate=0.045)
            slope = sum(x * normal[..., k] for k, x in enumerate(np.gradient(phi)))
            stretch = np.clip(0.03 + 0.97 * slope, 0.23, 2.8)
        self.phi = 8 * phi

    def at(self, points):
        q = np.moveaxis((points - 3.5) / 8, -1, 0)
        return ndi.map_coordinates(self.phi, q, order=1, mode="nearest")

    def modes(self, limit=3):
        if not self.points:
            return []
        d = self.at(np.vstack(self.points))
        w = np.concatenate(self.votes).astype(float)
        k = int(np.ceil(abs(d).max())) + 12
        h = np.floor(d).astype(int)
        a = d - h
        mass = np.bincount(h + k, w * (1 - a), 2 * k + 1)
        mass += np.bincount(h + k + 1, w * a, 2 * k + 1)
        mass = ndi.gaussian_filter1d(mass, 3.0)
        choices = np.flatnonzero((mass == ndi.maximum_filter1d(mass, 9)) & (mass > 0))
        levels = []
        for j in choices[np.argsort(-mass[choices], kind="stable")]:
            if all(abs(prev - (j - k)) >= 12 for prev in levels):
                levels.append(int(j - k))
            if len(levels) == limit:
                break
        return levels

    def support(self, points, rim=12):
        """Assign each position to an observed tile with full normal-sampling margin."""
        index = np.full(points.shape[:-1], -1, "i4")
        distance = np.full(index.shape, 127.5 - rim)
        for k, start in enumerate(self.starts):
            d = abs(points - (start + 127.5)).max(-1)
            use = d <= distance
            index[use] = k
            distance[use] = d[use]
        return index


    def mesh(self, level=None, *, point=None, flat=False):
        """One height for each tangent-plane site. Drop unsupported roots and steep jumps."""
        seed = None
        if point is not None:
            point = np.asarray(point, dtype=float)
            if point.shape != (3,) or not np.isfinite(point).all() or self.support(point[None])[0] < 0:
                raise ValueError("Put the mark inside the supported CT region")
            level = float(self.at(point[None])[0])
            seed = ((point - self.center) @ self.ax[:2].T + self.shift) / 2
        if level is None:
            raise ValueError("Supply a voted depth or a local CT point")
        plane = np.moveaxis(np.indices(tuple(self.shift.astype(int) + 1)), 0, -1) * 2
        xyz = self.center + (plane - self.shift) @ self.ax[:2]
        n = self.ax[2]
        div = np.where(abs(n) < 1e-8, 1e-8, n)
        a = -xyz / div
        b = (self.size - 1 - xyz) / div
        low = np.minimum(a, b).max(-1)
        high = np.maximum(a, b).min(-1)
        valid = low < high
        if flat:
            if point is None:
                raise ValueError("The plane control needs one mark")
            height = np.full(low.shape, (point - self.center) @ n)
            valid &= (low < height) & (height < high)
        else:
            for _ in range(17):
                mid = (low + high) * 0.5
                below = self.at(xyz + n * mid[..., None]) < level
                low = np.where(below, mid, low)
                high = np.where(below, high, mid)
            height = (low + high) * 0.5
            valid &= abs(self.at(xyz + n * height[..., None]) - level) < 0.12
        q = xyz + height[..., None] * n
        valid &= self.support(q) >= 0
        # A graph cannot represent a fold along the projection axis.
        for axis in (0, 1):
            h, live = [np.swapaxes(v, 0, axis) for v in (height, valid)]
            jump = (abs(np.diff(h, axis=0)) > 6) & live[1:] & live[:-1]
            live[1:] &= ~jump
            live[:-1] &= ~jump
        if seed is not None and not flat:
            i, j = np.floor(seed).astype(int)
            u, v = seed - [i, j]
            at = ((1 - max(u, v)) * height[i, j] + max(u - v, 0) * height[i + 1, j]
                  + min(u, v) * height[i + 1, j + 1] + max(v - u, 0) * height[i, j + 1])
            delta = float((point - self.center) @ n - at)
            if abs(delta) > 3 or not valid[i:i + 2, j:j + 2].all():
                return np.full_like(q, np.nan, dtype="f4")
            distance = np.maximum(abs(plane - 2 * np.array([i, j]) - 1) - 1, 0)
            q += n * (delta * np.exp(-0.5 * (distance ** 2).sum(-1) / 18**2))[..., None]
        q[~valid] = np.nan
        # Round as in the actual native float32 XYZ files before evaluating.
        q = (q + self.base).astype("f4") - self.base.astype("f4")
        return only_component(q, seed)

    def cut(self, mesh, get_raw):
        """Sample the original CT once per supported pixel, with half-voxel depth centering."""
        from .ink_reread import lattice

        p = lattice(mesh)
        ids = self.support(p, rim=10)
        dr, dc = np.gradient(p, axis=(0, 1))
        n = np.cross(dr, dc)
        norm = np.linalg.norm(n, axis=-1)
        valid = (ids >= 0) & np.isfinite(norm) & (norm > 1e-6)
        block = np.zeros((*valid.shape, 18), "u1")
        for i, start in enumerate(self.starts):
            inside = valid & (ids == i)
            if not inside.any():
                continue
            raw = get_raw(self.origins[i])
            x = p[inside] - start
            v = n[inside] / norm[inside, None]
            line = np.empty((len(x), 18), "u1")
            for j in range(18):
                line[:, j] = ndi.map_coordinates(raw, (x + (8.5 - j) * v).T, order=1)
            block[inside] = line
        return block, valid


def read(block, valid, model):
    """Use one score per valid surface pixel, with 64 pixels of context at each tile edge."""
    out = np.zeros(valid.shape, "f4")
    h, w = valid.shape
    for i, j in product(range(0, h, 256), range(0, w, 256)):
        if not valid[i:i + 256, j:j + 256].any():
            continue
        lo, left = max(0, i - 64), max(0, j - 64)
        section = np.s_[lo:i + 320, left:j + 320]
        part, ok = block[section], valid[section]
        f = model(part[..., 1:], ok)
        r = model(part[:, ::-1, 16::-1], ok[:, ::-1])[:, ::-1]
        z, x = i - lo, j - left
        out[i:i + 256, j:j + 256] = (f + r)[z:z + 256, x:x + 256] * 0.5
    return out


def describe(mesh):
    """Surface area under the same diagonal used for interpolation."""
    ok = np.isfinite(mesh).all(-1)
    good = ok[1:, 1:] & ok[:-1, 1:] & ok[1:, :-1] & ok[:-1, :-1]
    a, b = mesh[:-1, :-1][good], mesh[1:, :-1][good]
    c, d = mesh[1:, 1:][good], mesh[:-1, 1:][good]
    area = 0.5 * sum(
        np.linalg.norm(np.cross(i - a, c - a), axis=-1).sum(dtype=float) for i in (b, d)
    )
    return dict(
        vertices=int(ok.sum()), quads=int(good.sum()), components=int(ndi.label(good)[1]),
        area_voxels2=float(area),
    )


def main():
    from .ink_region import source
    from .ink_reread import v4
    import tifffile

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path, help="Local native uint8 ZYX NPY or Zarr")
    p.add_argument("out", type=Path)
    p.add_argument("--start-zyx", nargs=3, type=int, required=True)
    p.add_argument("--tiles-zyx", nargs=3, type=int, required=True, help="Counts at 192-voxel pitch")
    p.add_argument("--volume-id")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--point-xyz", nargs=3, type=float, help="One native point on the desired sheet")
    mode.add_argument("--weights", type=Path, help="Select by automatic ink votes with Argus v3")
    p.add_argument("--v4", type=Path, help="Read the exported sheet with Reader V4")
    p.add_argument("--fetch-weights", action="store_true")
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--fp32", action="store_true")
    args = p.parse_args()
    if args.out.exists() or min(args.tiles_zyx) < 1 or min(args.start_zyx) < 0:
        p.error("Give a new output folder, positive tile counts and nonnegative origin")
    volume = source(args.scan)
    origins = np.array(list(np.ndindex(*args.tiles_zyx))) * 192 + args.start_zyx
    if np.any(origins.max(0) + 256 > volume.shape):
        p.error("Provide complete CT tiles")

    def get(o):
        return np.asarray(volume[tuple(slice(i, i + 256) for i in o)])

    records = []
    if args.weights:
        from .ink_cube import InkCube
        from .ink_argus import reader
        from .ink_hunt import sample

        apply = reader(args.weights, fetch=args.fetch_weights, threads=args.threads, fp32=args.fp32)
    for i, origin in enumerate(origins):
        raw = get(origin)
        fields = sample(InkCube(raw, None, apply)) if args.weights else ()
        records.append(tile(raw, *fields))
        print("CT tiles", i + 1, "/", len(origins), flush=True)
    span = Span(origins, records)
    if args.point_xyz is not None:
        grid = span.mesh(point=np.array(args.point_xyz[::-1]) - span.base)
    else:
        levels = span.modes()
        if not levels:
            p.error("No common ink peak. Inspect the CT and give a point.")
        grid = span.mesh(levels[0])
    info = describe(grid)
    if info["quads"] == 0:
        p.error("No connected patch at the requested level")
    args.out.mkdir(parents=True, exist_ok=False)
    export(args.out / "span.tifxyz", grid, span.base, args.volume_id)
    info.update(origin=span.base.tolist(), axes=span.ax.tolist(), point_xyz=args.point_xyz)
    block, ok = span.cut(grid, get)
    tifffile.imwrite(args.out / "valid.tif", ok.astype("u1") * 255, metadata=None)
    tifffile.imwrite(args.out / "surface.tif", block[..., 9].copy(), metadata=None)
    if args.v4:
        prob = read(block, ok, v4(args.v4, args.fetch_weights, args.threads))
        tifffile.imwrite(args.out / "ink.tif", prob, metadata=None)
    (args.out / "span.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    print(json.dumps(info, allow_nan=False))


if __name__ == "__main__":
    main()
