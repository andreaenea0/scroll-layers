# SPDX-License-Identifier: MIT
"""Guide one common TIFXYZ with native XYZ marks at arbitrary positions."""
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.interpolate import RBFInterpolator
from . import ink_span as span


def smooth(sites, values, grid):
    """Thin plate interpolant, linear along the marks for a collinear set."""
    xy = sites - sites.mean(0)
    if len(sites) == 1:
        return np.full(grid.shape[:2], values[0], float)
    if np.min(np.linalg.norm(xy[:, None] - xy, axis=-1) + 10 * np.eye(len(xy))) < 4:
        raise ValueError("Separate the marks by at least four voxels in projection")
    _, singular, vt = np.linalg.svd(xy, full_matrices=False)
    if singular[1] < max(2, 0.06 * singular[0]):
        on = sites @ vt[0]
        order = np.argsort(on)
        if np.diff(on[order]).min() < 2:
            raise ValueError("Move the marks farther apart along the trace")
        return np.interp(grid @ vt[0], on[order], values[order])
    fit = RBFInterpolator(sites, values)
    return fit(grid.reshape(-1, 2)).reshape(grid.shape[:2])


def sample(height, seeds):
    """Barycentric value on each projected mark's native mesh triangle."""
    i, j = np.floor(seeds).astype(int).T
    u, v = seeds.T - (i, j)
    return ((1 - np.maximum(u, v)) * height[i, j]
            + np.maximum(u - v, 0) * height[i + 1, j]
            + np.minimum(u, v) * height[i + 1, j + 1]
            + np.maximum(v - u, 0) * height[i, j + 1])


def enforce(height, seeds, target):
    """Correct small discretization errors jointly, including at nearby marks."""
    delta = target - sample(height, seeds)
    if np.max(abs(delta)) > 3 or not np.isfinite(delta).all():
        raise ValueError("A mark misses the solved sheet. Check for a fold or split the box.")
    i, j = np.ogrid[:height.shape[0], :height.shape[1]]

    def kernel(seed):
        return np.exp(-((i - seed[0]) ** 2 + (j - seed[1]) ** 2) / (2 * 6**2))

    matrix = np.column_stack([sample(kernel(s), seeds) for s in seeds])
    if np.linalg.cond(matrix) > 1e6:
        raise ValueError("Ill-conditioned marks. Spread them out.")
    out = height.copy()
    for c, s in zip(np.linalg.solve(matrix, delta), seeds):
        out += c * kernel(s)
    if np.max(abs(out - height)) > 4:
        raise ValueError("Incompatible mark corrections")
    return out


def chart(obj, marks):
    marks = np.asarray(marks, dtype=float)
    if marks.ndim != 2 or marks.shape[1] != 3 or len(marks) == 0:
        raise ValueError("Supply at least one mark on a single sheet")
    if not np.isfinite(marks).all() or np.any(obj.support(marks) < 0):
        raise ValueError("Every mark needs native CT with margin on all sides")
    uvh = (marks - obj.center) @ obj.ax.T
    seeds = (uvh[:, :2] + obj.shift) / 2
    ij = np.floor(seeds).astype(int)
    if np.any(ij < 0) or np.any(ij >= obj.shift):
        raise ValueError("A mark lies outside the chart")
    uv = np.moveaxis(np.indices(tuple(obj.shift.astype(int) + 1)), 0, -1) * 2 - obj.shift
    return uvh, seeds, uv


def solve(obj, marks, *, direct=False):
    """Use physical height or the integrated CT layer coordinate as the interpoland."""
    marks = np.asarray(marks, dtype=float)
    uvh, seeds, uv = chart(obj, marks)
    n = obj.ax[2]
    base = obj.center + uv @ obj.ax[:2]
    if direct:
        height = smooth(uvh[:, :2], uvh[:, 2], uv)
        valid = np.isfinite(height)
    else:
        level = smooth(uvh[:, :2], obj.at(marks).astype(float), uv)
        div = np.where(abs(n) < 1e-8, 1e-8, n)
        a = -base / div
        b = (obj.size - 1 - base) / div
        low = np.minimum(a, b).max(-1)
        high = np.maximum(a, b).min(-1)
        valid = low < high
        for _ in range(17):
            mid = (low + high) * 0.5
            below = obj.at(base + n * mid[..., None]) < level
            low = np.where(below, mid, low)
            high = np.where(below, high, mid)
        height = (low + high) * 0.5
        valid &= abs(obj.at(base + n * height[..., None]) - level) < 0.12
    height = enforce(height, seeds, uvh[:, 2])
    return connect(obj, base, height, valid, seeds, marks)


def connect(obj, base, height, valid, seeds, marks):
    mesh = base + height[..., None] * obj.ax[2]
    live = valid & (obj.support(mesh) >= 0)
    for axis in (0, 1):
        a, b = [np.swapaxes(v, 0, axis) for v in (height, live)]
        jump = (abs(np.diff(a, axis=0)) > 6) & b[1:] & b[:-1]
        b[1:] &= ~jump
        b[:-1] &= ~jump
    mesh[~live] = np.nan
    mesh = (mesh + obj.base).astype("f4") - obj.base.astype("f4")
    mesh = span.only_component(mesh, seeds[0])
    errors = residual(mesh, seeds, marks)
    if not np.isfinite(errors).all() or np.max(errors) > 0.02:
        raise ValueError("The marks do not fit on one connected sheet with full quads")
    return mesh


def residual(mesh, seeds, marks):
    fitted = np.stack([sample(mesh[..., i], seeds) for i in range(3)], -1)
    return np.linalg.norm(marks - fitted, axis=1)


def collection(path, scan, volume, scale):
    """Read one VC3D collection and keep subvoxel coordinates."""
    from .point_io import scalar, declared, scan_id

    doc = json.loads(path.read_bytes())
    if not isinstance(doc, dict) or doc.get("vc_pointcollections_json_version") != "1":
        raise ValueError("Expected VC3D point collections JSON version 1")
    rows = doc.get("collections")
    if not isinstance(rows, dict) or len(rows) != 1:
        raise ValueError("Export one collection containing marks on a single sheet")
    group = next(iter(rows.values()))
    if not isinstance(group, dict) or not isinstance(group.get("points"), dict):
        raise ValueError("Missing point group")
    frame = declared(doc, group, {"scale_factor": scale})
    uid = scan_id(scan, volume)
    if frame.get("volume_uuid", uid) != uid:
        raise ValueError("Check that the points and scan refer to the same volume")
    factor = frame.get("scale_factor", 1)
    xyz = []
    for item in group["points"].values():
        v = item.get("p") if isinstance(item, dict) else None
        if not isinstance(v, list) or len(v) != 3:
            raise ValueError("Expected XYZ triples")
        xyz.append([scalar(scalar(c) / factor) for c in v])
    return np.asarray(xyz, float), uid


def cover(shape, points, margin=64):
    """Center a rectangular lattice of overlapping complete tiles on the marked box."""
    points = np.asarray(points, float)
    shape = np.asarray(shape, int)
    if points.ndim != 2 or points.shape[1] != 3 or len(points) < 1:
        raise ValueError("Supply XYZ marks")
    if not np.isfinite(points).all() or np.any(points < 16) or np.any(points > shape - 17):
        raise ValueError("Keep the marks at least 16 voxels from the scan boundary")
    if margin < 16:
        raise ValueError("Use a margin of at least 16 voxels")
    count = np.maximum(1, 1 + np.ceil((np.ptp(points, axis=0) + 1 + 2 * margin - 256) / 192).astype(int))
    size = 256 + 192 * (count - 1)
    if np.any(size > shape):
        # A finite local input may have less surrounding CT than requested.
        count = np.minimum(count, 1 + (shape - 256) // 192)
        size = 256 + 192 * (count - 1)
    center = (points.min(0) + points.max(0)) / 2
    low = np.rint(center - (size - 1) / 2).astype(int).clip(0, shape - size)
    if np.any(points < low + 12) or np.any(points > low + size - 13):
        raise ValueError("Provide more CT to cover every mark with whole tiles")
    return low, count


def main(argv=None):
    import tifffile
    from .ink_region import source
    from .ink_reread import v4

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path, help="Local uint8 level-zero scan, NPY or Zarr")
    p.add_argument("out", type=Path)
    start = p.add_mutually_exclusive_group(required=True)
    start.add_argument("--csv", type=Path, help="Headerless X,Y,Z rows in native voxels")
    start.add_argument("--collection", type=Path, help="VC3D: one collection on one sheet")
    p.add_argument("--volume-id")
    p.add_argument("--point-scale", type=float, help="VC3D stored units per native voxel")
    p.add_argument("--margin", type=int, default=64)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--slope", action="store_true", help="Refine by the CT normals along the fitted sheet")
    mode.add_argument("--direct", action="store_true", help="Control: interpolate physical height")
    p.add_argument("--v4", type=Path)
    p.add_argument("--fetch-weights", action="store_true")
    p.add_argument("--threads", type=int, default=2)
    a = p.parse_args(argv)
    if a.out.exists() or a.out.resolve().is_relative_to(a.scan.resolve()):
        p.error("Give a new output folder outside the scan")
    if a.collection:
        xyz, a.volume_id = collection(a.collection, a.scan, a.volume_id, a.point_scale)
    else:
        if a.point_scale is not None:
            p.error("--point-scale applies to a VC3D collection")
        xyz = np.loadtxt(a.csv, delimiter=",", ndmin=2)
    volume = source(a.scan)
    zyx = xyz[:, ::-1] if xyz.ndim == 2 else xyz
    low, count = cover(volume.shape, zyx, a.margin)
    origins = low + 192 * np.array(list(np.ndindex(*count)))

    def get(o):
        return np.asarray(volume[tuple(slice(i, i + 256) for i in o)])

    records = []
    for i, o in enumerate(origins):
        records.append(span.tile(get(o)))
        print("CT tiles", i + 1, "/", len(origins), flush=True)
    obj = span.Span(origins, records)
    points = zyx - obj.base
    mesh = solve(obj, points, direct=a.direct)
    change = {}
    if a.slope:
        from . import ink_slope
        tensor = ink_slope.pack(obj, lambda i: ink_slope.tensor(get(origins[i])))
        mesh, change = ink_slope.refine(obj, mesh, points, tensor)
        del tensor
    seeds = chart(obj, points)[1]
    info = span.describe(mesh)
    if a.slope:
        info["normal_refinement"] = change
    info.update(origin_zyx=low.tolist(), tiles_zyx=count.tolist(), marks_xyz=xyz.tolist(),
                direct=a.direct, max_mark_error=float(residual(mesh, seeds, points).max()))
    block, ok = obj.cut(mesh, get)
    a.out.mkdir(parents=True, exist_ok=False)
    span.export(a.out / "sheet.tifxyz", mesh, obj.base, a.volume_id)
    tifffile.imwrite(a.out / "valid.tif", ok.astype("u1") * 255, metadata=None)
    tifffile.imwrite(a.out / "surface.tif", block[..., 9].copy(), metadata=None)
    (a.out / "sheet.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    if a.v4:
        prob = span.read(block, ok, v4(a.v4, a.fetch_weights, a.threads))
        tifffile.imwrite(a.out / "ink.tif", prob, metadata=None)
    print(json.dumps(info, allow_nan=False))


if __name__ == "__main__":
    main()
