# SPDX-License-Identifier: MIT
"""Open one local sheet from a single native mark and a CT crop.

Optionally use the public M7 volume, registered to the same acquisition.
Estimates one connected height graph, which cannot follow a fold-back.
All internal coordinates and normals are ZYX. CLI marks are native XYZ.
"""
from pathlib import Path
import argparse
import hashlib
import json

import numpy as np
from scipy import ndimage as ndi

from . import ink_tie as tie, ink_span as span, ink_slope as slope
from .ribbon_ordinal import _phase, _lift, _transport


def band(obj, mesh, get, m7=None):
    """Sample a 97-voxel profile at every other knot in the original chart.

    An optional M7 callable takes half-open ZYX bounds in native coordinates.
    Missing CT outside a union of tiles is NaN, never a dark ridge.
    """
    base = mesh[::2, ::2].astype(float)
    ok = np.isfinite(base).all(-1)
    if not ok.any():
        raise ValueError("No complete sites on the original sheet")
    if m7 is None:
        grid = np.full(tuple(obj.size), np.nan, dtype="f")
        for o, st in zip(obj.origins, obj.starts):
            grid[tuple(slice(k, k + 256) for k in st)] = get(o)
        points = base[ok]
    else:
        pos = base[ok] + obj.base
        lo = np.floor(pos.min(0) - np.abs(obj.ax[2]) * 48).astype(int)
        hi = np.ceil(pos.max(0) + np.abs(obj.ax[2]) * 48).astype(int) + 1
        grid = m7(lo, hi)
        if grid.dtype != np.uint8 or grid.shape != tuple(hi - lo):
            raise ValueError("Expected uint8 M7 on the requested native voxel grid")
        points = pos - lo
    raw = np.full((*ok.shape, 97), np.nan, "f")
    raw[ok] = np.stack(
        [
            ndi.map_coordinates(
                grid, (points + obj.ax[2] * k).T, order=1, output="f4", mode="constant", cval=np.nan
            )
            for k in range(-48, 49)
        ],
        1,
    )
    return raw


def branch(raw, graph, seed):
    """Select a lift near the most coherent M7 crest in an eight-voxel aperture."""
    ij = np.indices(raw.shape[:2]).reshape(2, -1).T
    r2 = np.sum((ij - seed[0]) ** 2, axis=1)
    w = np.exp(-r2 / (2 * 2**2))
    loc = np.nan_to_num(raw.reshape(-1, 97)[w > 0.001])
    profile = (w[w > 0.001] @ loc) / w.sum()
    depths = np.arange(-48, 49)
    score = ndi.gaussian_filter1d(profile, 1) * np.exp(-0.5 * (depths / 6) ** 2)
    peak = int(depths[np.argmax(score)]) if score.max() >= 5 else 0
    if not np.any(raw > 0):
        raise ValueError("M7 is empty across this crop. Check registration and coverage")
    # Only for period estimation, extend the graph to the nearest supported knot.
    ii = ndi.distance_transform_edt(~np.isfinite(graph), return_indices=True, return_distances=False)
    g0 = graph[tuple(ii)]
    m = np.pad(np.nan_to_num(raw[..., ::2]), ((0, 0), (0, 0), (8, 8)))
    depth = np.arange(-64, 65, 2)
    offset = np.zeros_like(g0, "f")

    def at(f):
        return ndi.map_coordinates(f, seed.T, order=1)[0]

    gauges = []
    for i in range(5):
        phase, strength, period = _phase(m, depth, offset, g0, 2.8 * 0.8**i)
        smooth, lifted = _lift(phase, strength)
        move = period * (lifted if i == 4 else 0.4 * smooth + 0.6 * lifted)
        gauge = np.rint((at(offset + move) - peak) / at(period))
        gauges.append(int(gauge))
        move -= period * gauge
        offset = ndi.gaussian_filter(offset + (0.75 if i != 4 else 1.0) * move, 1.25)
        np.clip(offset, -42, 42, out=offset)
    for _ in range(2):
        offset += _transport(m, offset)
    return ndi.gaussian_filter(offset, 2.0), dict(
        method="M7", crest=peak, local_strength=float(score.max()), cycles=gauges
    )


def tilt(z, seed, radius, start, width=48, band=6):
    """Align the texture of nearby profiles by optimizing two tilt parameters.

    Each objective evaluation resamples the central part of the profiles
    with a cubic B-spline, then sums the squared mean contrast at each depth.
    The analytic gradient is computed from first differences of coefficients.
    """
    from scipy.optimize import minimize

    h, w, _ = z.shape
    xy = (np.indices((h, w)).reshape(2, -1).T - seed[0]) * 4
    r2 = (xy**2).sum(1)
    good = np.isfinite(z[..., 48]).ravel() & (r2 < (width * 2.7) ** 2)
    if good.sum() < 16:
        raise ValueError("Too little CT around the mark")
    a = np.exp(-0.5 * r2[good] / width**2)
    a = a / a.sum()
    p = xy[good]
    raw = z.reshape(-1, 97)[good].copy()
    ok = np.isfinite(raw)
    raw[~ok] = 0
    background = ndi.gaussian_filter1d(raw, band) / np.maximum(
        0.05, ndi.gaussian_filter1d(ok.astype("f"), band)
    )
    raw -= background * ok
    raw = ndi.gaussian_filter1d(raw, 1.35)
    k = np.arange(-32, 33, 2)
    depth = np.exp(-0.5 * (k / radius) ** 2)
    v = ndi.spline_filter1d(raw, order=3, axis=-1, output="f4")

    def score(theta):
        proposed = (p @ theta)[:, None] + 48 + k
        offs = np.clip(proposed, 1.0, 94.9999)
        i = np.floor(offs).astype(int)
        f = offs - i
        r = np.arange(len(v))[:, None]
        va = v[r, i - 1]
        vb = v[r, i]
        vc = v[r, i + 1]
        vd = v[r, i + 2]
        y = (
            va * (1 - f) ** 3 / 6
            + vb * ((0.5 * f - 1) * f * f + 2 / 3)
            + vc * ((0.5 * (1 - f) - 1) * (1 - f) ** 2 + 2 / 3)
            + vd * f**3 / 6
        )
        dy = 0.5 * (vb - va) * (1 - f) ** 2 + (vc - vb) * (0.5 + f * (1 - f)) + 0.5 * (vd - vc) * f * f
        dy[proposed != offs] = 0.0
        center = y.T @ a
        coeff = center * depth
        loss = coeff @ center
        grad = 2 * (a * (dy @ coeff)) @ p
        return -loss, -grad

    opt = minimize(
        score, start, method="L-BFGS-B", jac=True, bounds=[(-0.25, 0.25)] * 2, options={"maxiter": 16}
    )
    return (xy @ opt.x).reshape(h, w), opt.x, -opt.fun


def contrast(z, seed):
    """Raw CT fallback, for coherent nearly planar texture near the mark."""
    st = [0.0, 0.0]
    for r in [16, 8, 6]:
        dis, st, power = tilt(z, seed, r, st)
    yy, xx = np.indices(dis.shape)
    weight = np.exp(-((yy - seed[0, 0]) ** 2 + (xx - seed[0, 1]) ** 2) / (2 * 12**2))
    v = np.arange(-12, 13)
    p0 = ndi.map_coordinates(
        z,
        np.broadcast_arrays(yy[..., None], xx[..., None], 48 + dis[..., None] + v),
        order=1,
        mode="constant",
        cval=np.nan,
    )
    avg = np.nansum(weight[..., None] * p0, axis=(0, 1)) / np.maximum(
        np.nansum(weight[..., None] * np.isfinite(p0), axis=(0, 1)), 1.0e-10
    )
    s = ndi.gaussian_filter1d(avg, 1.2)
    f = (s - np.mean(s)) * np.exp(-0.5 * (v / 4) ** 2)
    if f.max() < 1.0e-6 or power < 1.0e-6:
        raise ValueError("No detectable CT texture at the mark")
    peak = int(v[np.argmax(f)])
    return dis + peak, dict(method="CT", crest=peak, slopes=st.tolist(), power=float(power))


def fix_sheet(obj, mesh, marks, dis, width=11):
    """Reproject the mark without changing the shift on the whole panel."""
    uvh, seeds, uv = tie.chart(obj, marks)
    yx = np.indices(mesh.shape[:2])
    delta = ndi.map_coordinates(dis, yx * 0.5, order=3, mode="nearest")
    height = (mesh.astype(float) - obj.center) @ obj.ax[2]
    valid = np.isfinite(height)
    raw = np.nan_to_num(height) + delta
    residual = tie.sample(raw, seeds) - uvh[:, 2]
    r = np.sum((yx - seeds[0, :, None, None]) ** 2, axis=0)
    raw -= residual[0] * np.exp(-0.5 * r / width**2)
    move = tie.enforce(raw, seeds, uvh[:, 2])
    return tie.connect(obj, obj.center + uv @ obj.ax[:2], move, valid, seeds, marks)


def refine(obj, mesh, marks, get, m7=None, *, stability=False):
    """Adjust a one-mark Ink Slope grid. No reference or ink model is used."""
    if np.shape(marks) != (1, 3):
        raise ValueError("Use exactly one native ZYX mark")
    seed = tie.chart(obj, marks)[1] / 2
    raw = band(obj, mesh, get, m7)
    if m7 is None:
        if stability:
            raise ValueError("The stability check requires M7")
        delta, info = contrast(raw, seed)
    else:
        graph = (mesh[::2, ::2].astype(float) - obj.center) @ obj.ax[2]
        if stability:
            from .ink_cycle import candidates
            bank, winner, info = candidates(raw, graph, seed)
            delta = bank[winner]
        else:
            delta, info = branch(raw, graph, seed)
    info.update(
        profile_sha256=hashlib.sha256(raw.tobytes()).hexdigest(),
        shape=list(raw.shape),
        initial_pull=float(ndi.map_coordinates(delta, seed.T, order=1)[0]),
    )
    result = fix_sheet(obj, mesh, marks, delta)
    return result, info


def local_m7(volume):
    def read(lo, hi):
        if np.any(lo < 0) or np.any(hi > np.array(volume.shape)):
            raise ValueError("The M7 volume needs to cover all rays at native pitch")
        return np.asarray(volume[tuple(slice(i, j) for i, j in zip(lo, hi))])

    return read


def centered(shape, point, count):
    """A regular lattice of 256 cubes separated by 192 in the native volume."""
    count = np.asarray(count, int)
    if count.shape != (3,) or np.any((count < 1) | (count > 64)):
        raise ValueError("Give three positive tile counts in ZYX")
    shape = np.asarray(shape)
    size = 256 + (count - 1) * 192
    if np.any(size > shape):
        raise ValueError("Provide more CT or ask for fewer tiles")
    if np.shape(point) != (3,) or not np.isfinite(point).all():
        raise ValueError("One finite native point required")
    lo = np.rint(point - (size - 1) / 2).astype(int).clip(0, shape - size)
    if np.any(point < lo + 16) or np.any(point > lo + size - 17):
        raise ValueError("Keep the mark at least 16 voxels from the scan boundary")
    return lo + 192 * np.array(list(np.ndindex(*count)))


def reconstruct(origins, xyz, get, m7=None, *, stability=False):
    """Fit one mark on a regular 192-stride array of 256-cube CT tiles."""
    records = []
    for i, o in enumerate(origins, 1):
        records.append(span.tile(get(o)))
        print("CT tiles", i, "/", len(origins), flush=True)
    obj = span.Span(origins, records)
    marks = xyz[None, ::-1] - obj.base
    start_mesh = tie.solve(obj, marks)
    tensor = slope.pack(obj, lambda i: slope.tensor(get(origins[i])))
    mesh, adjust = slope.refine(obj, start_mesh, marks, tensor)
    del tensor
    sheet, meta = refine(obj, mesh, marks, get, m7, stability=stability)
    if meta.get("stability", {}).get("split"):
        print("Multiple layers are plausible. Inspect a second location before using this sheet.")
    seeds = tie.chart(obj, marks)[1]
    info = span.describe(sheet)
    info.update(
        origin_zyx=obj.base.tolist(),
        tiles_zyx=list(map(int, np.ptp(origins, axis=0)//192 + 1)),
        mark_xyz=xyz.tolist(),
        normal_refinement=adjust,
        phase=meta,
        max_mark_error=float(tie.residual(sheet, seeds, marks).max()),
    )
    return obj, sheet, info


def main(argv=None):
    import tifffile
    from .ink_region import source
    from .ink_reread import v4

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path, help="Local full native uint8 ZYX NPY or Zarr")
    p.add_argument("out", type=Path)
    start = p.add_mutually_exclusive_group(required=True)
    start.add_argument("--at", type=float, nargs=3, metavar=("X", "Y", "Z"))
    start.add_argument("--collection", type=Path, help="One VC3D point in one collection")
    p.add_argument("--point-scale", type=float)
    p.add_argument("--volume-id")
    p.add_argument("--tiles", nargs=3, type=int, default=[2, 2, 2], metavar=("NZ", "NY", "NX"))
    p.add_argument("--stability", action="store_true", help="Check neighboring phase choices with M7")
    p.add_argument("--m7", type=Path, help="Registered native M7 uint8 ZYX NPY or Zarr")
    p.add_argument("--v4", type=Path, help="Optional Reader V4 weights")
    p.add_argument("--fetch-weights", action="store_true")
    p.add_argument("--threads", type=int, default=2)
    a = p.parse_args(argv)
    if a.out.exists() or any(a.out.resolve().is_relative_to(v.resolve()) for v in (a.scan, a.m7) if v):
        p.error("Use a new output directory outside both inputs")
    if a.collection:
        xyz, a.volume_id = tie.collection(a.collection, a.scan, a.volume_id, a.point_scale)
        if xyz.shape != (1, 3):
            p.error("Use one collection with exactly one point")
        xyz = xyz[0]
    else:
        if a.point_scale is not None:
            p.error("--point-scale applies to a VC3D collection")
        xyz = np.asarray(a.at, float)
    ct = source(a.scan)
    m7 = None
    if a.stability and not a.m7:
        p.error("--stability requires --m7")
    if a.m7:
        predictions = source(a.m7)
        if ct.shape != predictions.shape:
            p.error("M7 and CT must have the same native extent")
        m7 = local_m7(predictions)
    origins = centered(ct.shape, xyz[::-1], a.tiles)

    def get(o):
        return np.asarray(ct[tuple(slice(k, k + 256) for k in o)])

    obj, sheet, info = reconstruct(origins, xyz, get, m7, stability=a.stability)
    block, ok = obj.cut(sheet, get)
    a.out.mkdir(parents=True, exist_ok=False)
    span.export(a.out / "sheet.tifxyz", sheet, obj.base, a.volume_id)
    tifffile.imwrite(a.out / "valid.tif", ok.astype("u1") * 255, metadata=None)
    tifffile.imwrite(a.out / "surface.tif", block[..., 9].copy(), metadata=None)
    if a.v4:
        prob = span.read(block, ok, v4(a.v4, a.fetch_weights, a.threads))
        tifffile.imwrite(a.out / "ink.tif", prob, metadata=None)
    (a.out / "sheet.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
    print(json.dumps(info, allow_nan=False))


if __name__ == "__main__":
    main()
