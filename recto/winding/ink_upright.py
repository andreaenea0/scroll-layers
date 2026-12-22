# SPDX-License-Identifier: MIT
"""Project grown TIFXYZ surfaces to local upright patches for Reader V3.

Surface coordinates are XYZ. Array points and 2D transforms use row, column.
All positions in the scan are native voxels. No reference or ink prior is used.
"""
from pathlib import Path
import argparse, json
from itertools import product
import numpy as np
from scipy import ndimage as ndi

from . import render_compat as render, read_one


def geometry(xyz, step):
    good = (np.isfinite(xyz) & (xyz >= 0)).all(-1)
    live = ndi.minimum_filter(good.astype("u1"), size=3, mode="constant") > 0
    jac = np.stack(np.gradient(xyz.astype(float), axis=(0, 1)), -1) / step
    return live, jac


def matrix(angle):
    t = np.deg2rad(angle)
    return np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])


def basis(live, jac, center, global_angle, metric=True):
    """Map upright output deltas to increments on the original canvas."""
    y, x = (np.array(center) - 2.5).round().astype(int)
    patch = np.s_[max(y - 2, 0) : y + 8, max(x - 2, 0) : x + 8]
    j = jac[patch][live[patch]]
    if len(j) < 6:
        return matrix(global_angle)
    if metric:
        g = np.median(j.swapaxes(1, 2) @ j, axis=0)
        val, vec = np.linalg.eigh(g)
        if val[0] < 1.0e-6:
            return matrix(global_angle)
        s = (vec * np.clip(1 / np.sqrt(val), 0.75, 1.33)) @ vec.T
    else:
        s = np.eye(2)
    a = s @ np.median(j[:, 2, :], axis=0)
    if np.linalg.norm(a) < 0.1:
        return matrix(global_angle)
    u, v = a / np.linalg.norm(a)
    return s @ np.array([[u, -v], [v, u]])


def coordinates(xyz, step, center, affine, size):
    """Bilinear position and nearest-knot normal of the original VC3D grid."""
    ij = coords(size)
    uv = ij @ affine.T / step + center
    i, j = np.floor(uv).astype(int).transpose(2, 0, 1)
    a, b = np.rint(uv).astype(int).transpose(2, 0, 1)
    h, w = xyz.shape[:2]
    ok = (i >= 0) & (j >= 0) & (i + 1 < h) & (j + 1 < w) & (a >= 1) & (b >= 1) & (a + 1 < h) & (b + 1 < w)
    for arr in (i, j, a, b):
        arr[~ok] = 1
    u, v = (uv - np.stack((i, j), -1)).astype("f").transpose(2, 0, 1)
    u, v = u[..., None], v[..., None]
    p, q, r, s = xyz[i, j], xyz[i, j + 1], xyz[i + 1, j], xyz[i + 1, j + 1]
    left, right, up, down = xyz[a, b - 1], xyz[a, b + 1], xyz[a - 1, b], xyz[a + 1, b]
    for g in (p, q, r, s, left, right, up, down):
        ok &= (np.isfinite(g) & (g >= 0)).all(-1)
    loc = ((1 - v) * p + v * q) * (1 - u) + ((1 - v) * r + v * s) * u
    n = np.cross(right - left, down - up)
    mag = np.linalg.norm(n, axis=-1)
    ok &= (mag > 1.0e-6) & np.isfinite(mag) & np.isfinite(loc).all(-1)
    n = np.divide(n, mag[..., None], out=np.zeros_like(n), where=ok[..., None])
    return loc, n, ok


def coords(side):
    return np.moveaxis(np.indices((side, side), dtype="f"), 0, -1) - (side - 1) * 0.5


def stack(source, xyz, step, center, affine, reverse, size=288):
    """Sample 17 of 28 planes after reversing normal and selecting direction."""
    p, n, valid = coordinates(xyz, step, center, affine, size)
    # Forward channels 6 to 22 in the 28-plane stack, reverse 21 down to 5.
    factors = (np.arange(17, dtype="f") - 7.5) * (1 if reverse else -1)
    p = p[..., ::-1]
    n = n[..., ::-1]
    values = np.zeros((size, size, 17), "u1")
    if hasattr(source, "supported"):
        valid &= source.supported(p, n)
    for y, x in product(range(0, size, 112), repeat=2):
        sl = np.s_[y : y + 112, x : x + 112]
        ok = valid[sl]
        if not ok.any():
            continue
        pos = p[sl][ok][:, None, :]
        norm = n[sl][ok][:, None, :]
        # Use a buffer at the cut boundary. For example 8618.699 minus
        # 8.5 * 0.08231291 rounds up to 8618 in float32. At a local
        # origin of 8618 the trilinear sample needs the preceding voxel.
        raw, origin = source.cut(pos.astype(float), norm.astype(float), 20)
        z = pos[:, 0] - origin
        view = values[sl]
        for k, factor in enumerate(factors):
            loc = z + factor * norm[:, 0]
            vals = ndi.map_coordinates(raw, loc.T, order=1, mode="constant", cval=np.nan, output="f")
            if not np.isfinite(vals).all():
                raise ValueError("Missing CT support")
            view[..., k][ok] = vals.astype("u1")
    return values, valid


def project(field, grid):
    return ndi.map_coordinates(field, np.moveaxis(grid, -1, 0), order=1, mode="constant", cval=0)


def rotate(raw, mask, affine, size):
    source = coords(size) @ affine.T + (len(raw) - 1) / 2
    valid = project(mask.astype("f"), source) > 0.99999
    values = np.stack([project(raw[..., k], source) for k in range(raw.shape[-1])], -1)
    values[~valid] = 0
    return values, valid


def read(model, values, valid, affine, output):
    if not valid.any():
        return np.zeros((output, output), "f"), np.zeros((output, output), bool)
    prob = model(values, valid)
    back = coords(output) @ np.linalg.inv(affine).T + (len(values) - 1) / 2
    ok = project(valid.astype("f"), back) > 0.99999
    out = project(prob, back)
    out[~ok] = 0
    return out, ok


RULES = ("raw", "rotated", "global", "local", "metric")


def tile(source, xyz, step, cent, geometry_cache, model, angle, reverse, *, rules=RULES):
    """Score one group of 6 x 6 grid knots plus a smoothing margin."""
    size = 288
    out = 144
    if not 19.99 <= step <= 20.01:
        raise ValueError("Expected grid spacing of 20 voxels")
    live, j = geometry_cache
    raw = None
    for name in rules:
        if name not in RULES:
            raise ValueError("Unknown sampling rule")
        a = matrix(angle)
        if name in ("raw", "rotated"):
            if raw is None:
                raw = stack(source, xyz, step, cent, np.eye(2), reverse, size=416)
            if name == "raw":
                v, ok = [np.ascontiguousarray(t[64:-64, 64:-64]) for t in raw]
                a = np.eye(2)
            else:
                v, ok = rotate(*raw, a, size)
        else:
            if name != "global":
                a = basis(live, j, cent, angle, metric=name == "metric")
            v, ok = stack(source, xyz, step, cent, a, reverse, size=size)
        result, support = read(model, v, ok, a, out)
        yield name, result, support, a


def canvas(source, xyz, scale, crop, model, angle, reverse, *, rule="metric"):
    """Read a crop in the original flat canvas, preserving holes and coordinates."""
    step = 1 / float(scale)
    if abs(step - 20) > 0.01:
        raise ValueError("This reader expects 20-voxel knot spacing")
    step = 20
    y, x, h, w = crop
    if min(y, x) < 0 or min(h, w) < 1 or y + h > len(xyz) * step or x + w > xyz.shape[1] * step:
        raise ValueError("Check crop dimensions")
    ink = np.zeros((h, w), "f")
    seen = np.zeros((h, w), bool)
    geo = geometry(xyz, step)
    transforms = []
    for i, j in product(
        range((y + 10) // 120, (y + h + 9) // 120 + 1), range((x + 10) // 120, (x + w + 9) // 120 + 1)
    ):
        cent = np.array([i * 6 + 2.5, j * 6 + 2.5])
        _, result, mask, a = next(
            tile(source, xyz, step, cent, geo, model, angle, reverse, rules=(rule,))
        )
        # Each group owns [120*i - 10, 120*i + 110) on the original canvas.
        # Move the half-knot margin to the next group without averaging outputs.
        off = (cent * step - 72).astype(int)
        lo = np.maximum([y, x], off + 12)
        hi = np.minimum([y + h, x + w], off + 132)
        if (hi <= lo).any():
            continue

        def region(origin):
            return tuple(slice(k, l) for k, l in zip(lo - origin, hi - origin))

        aout = region(np.array([y, x]))
        ink[aout] = result[region(off)]
        seen[aout] = mask[region(off)]
        transforms.append(dict(center=cent.tolist(), matrix=a.tolist()))
    return ink, seen, transforms


def main():
    import tifffile
    from . import ink_setup
    import sys

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("volume", help="Local native uint8 Zarr or supported public URL")
    p.add_argument("segment", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--crop", type=int, nargs=4, required=True, metavar=("ROW", "COLUMN", "HEIGHT", "WIDTH")
    )
    p.add_argument("--direction", choices=["reverse", "forward"], required=True)
    p.add_argument(
        "--angle",
        type=float,
        default=0,
        help="Global fallback in degrees, scipy.ndimage.rotate convention",
    )
    p.add_argument("--rule", choices=RULES, default="metric")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    if a.threads < 1 or a.out.exists() or not np.isfinite(a.angle):
        p.error("Use a new destination, positive threads and finite angle")
    if a.out.resolve().is_relative_to(a.segment.resolve()):
        p.error("Keep output separate from the input segment")
    if not a.volume.startswith("https://") and a.out.resolve().is_relative_to(Path(a.volume).resolve()):
        p.error("Write outside the scan")
    src = a.cache / "villa-reader"
    if not a.fetch and not all((src / k).is_file() for k in ink_setup.FILES):
        p.error("Run setup first or use --fetch")
    ink_setup.install(src)
    sys.path.insert(0, str(src.resolve()))
    mesh, scale = render.mesh(a.segment)
    reader = read_one.load_reader("v3", a.cache, a.fetch, a.threads)
    source = render.Source(a.volume, cache=a.cache, fetch=a.fetch and a.volume.startswith("https://"))
    ink, seen, records = canvas(
        source, mesh, scale, a.crop, reader, a.angle, a.direction == "reverse", rule=a.rule
    )
    if not seen.any():
        raise ValueError("No supported scores in crop")
    a.out.mkdir(parents=True, exist_ok=False)
    tifffile.imwrite(a.out / "ink.tif", ink, metadata=None)
    tifffile.imwrite(a.out / "valid.tif", seen.astype("u1") * 255, metadata=None)
    report = dict(
        crop=a.crop,
        rule=a.rule,
        angle=a.angle,
        direction=a.direction,
        valid=int(seen.sum()),
        transforms=records,
        ct_sha256=source.hashes,
    )
    (a.out / "sampling.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(int(seen.sum()), "valid pixels in original canvas coordinates")


if __name__ == "__main__":
    main()
