"""Follow one native XYZ point or Ink Cube peak with no precomputed mesh or weights."""

import argparse
from copy import copy
import json
from pathlib import Path
import uuid
import numpy as np
from scipy import ndimage as ndi
import tifffile

from .ink_field import Leaves, cosine_field, principal


def coarse(chart):
    """Estimate a slower-varying normal field. Keep the same projection axes."""
    _, n = principal(chart.cube, None, pre=1.65, blur=14.0)
    if np.median(n @ chart.ax[2]) < 0:
        n = -n
    stretch = np.ones(n.shape[:3], dtype="f4")
    for _ in range(10):
        phi = cosine_field(n * stretch[..., None], rate=0.065)
        align = sum(a * n[..., i] for i, a in enumerate(np.gradient(phi)))
        stretch = np.clip(0.035 + 0.965 * align, 0.24, 2.7)
    out = copy(chart)
    out.phi = 4.0 * phi
    out.fast = ndi.spline_filter(out.phi, order=3, output="f4", mode="mirror")
    return out


def anchored(chart, seed, *, plane=False):
    """TIFXYZ vertices at two-voxel pitch, in local ZYX. Exclude disconnected islands."""
    seed = np.asarray(seed, dtype=float)
    if seed.shape != (3,) or not np.isfinite(seed).all() or np.any(seed < 0) or np.any(seed > 255):
        raise ValueError("Check seed in the 256-cubed scan context")
    rc, depth = chart.coords(seed[None, :])
    axis = chart.ax[2]
    base = chart.allbase[::2, ::2]
    h0 = (seed - chart.center) @ axis
    rejected = np.full_like(base, np.nan)
    if plane:
        h = h0
        ok = np.ones(base.shape[:2], dtype=bool)
    else:
        surf = chart.surface(float(depth[0]))
        if surf is None:
            return rejected
        p, _, keep = surf
        ok = keep[::2, ::2].copy()
        initial = (p[::4, ::4] - chart.center) @ axis
        yx = np.indices(base.shape[:2], dtype="f4") / 2
        h = ndi.map_coordinates(initial, yx, order=3, mode="nearest")
        h += h0 - ndi.map_coordinates(h, (rc / 2).T, order=1, mode="nearest")[0]
    points = base + np.asarray(h)[..., None] * axis
    ok &= np.all((points >= 1) & (points <= 254), axis=-1)
    cells = ok[1:, 1:] & ok[:-1, 1:] & ok[1:, :-1] & ok[:-1, :-1]
    labels, n = ndi.label(cells)
    if not n:
        return rejected
    ij = np.clip(np.floor(rc[0] / 2).astype(int), 0, np.array(labels.shape) - 1)
    component = labels[tuple(ij)]
    if not component:
        return rejected
    faces = labels == component
    keep = np.zeros_like(ok)
    for i, j in np.ndindex(2, 2):
        keep[i : i + faces.shape[0], j : j + faces.shape[1]] |= faces
    return np.where(keep[..., None], points, np.nan).astype("f4")


def trace(raw, seed, *, align=False):
    if raw.max() == raw.min():
        raise ValueError("No intensity variation in the CT")
    chart = coarse(Leaves(raw, None))
    mesh = anchored(chart, seed)
    if align:
        from .ink_register import register

        return register(chart, seed, mesh)
    return mesh


def read_box(path, xyz=None, peak=None):
    """Return one raw ZYX context, its full-volume offset and the seed in local ZYX."""
    import zarr
    from .ink_region import source, slices

    archive = Path(path) / "cube.ome.zarr"
    if archive.is_dir():
        cube = zarr.open_group(str(archive), mode="r")
        info = cube.attrs["scroll_layers"]
        a = cube["0"]
        if info.get("channels") != ["raw_ct", "ink_score"] or a.shape != (2, 256, 256, 256):
            raise ValueError("Check review")
        start = np.array(info["origin_zyx"])
        raw = a[0]
        if start.shape != (3,) or np.any(start < 0) or not np.array_equal(raw, raw.astype("u1")):
            raise ValueError("Check CT")
        if peak is not None:
            from .ink_volume import highlight

            peaks = highlight(a[1])
            if not 1 <= peak <= len(peaks):
                raise ValueError("Choose a rank present in peaks.csv")
            seed = np.asarray(peaks[peak - 1][0], dtype=float)
        else:
            seed = np.asarray(xyz, dtype=float)[::-1] - start
        return raw.astype("u1"), start, seed
    if peak is not None:
        raise ValueError("Use --peak with an ink_volume review only")
    p = np.asarray(xyz, dtype=float)[::-1]
    a = source(path)
    if (
        p.shape != (3,)
        or not np.isfinite(p).all()
        or np.any(p < 0)
        or np.any(p > np.asarray(a.shape) - 1)
    ):
        raise ValueError("Seed must lie in the scan")
    start = np.clip(np.floor(p).astype(int) - 127, 0, np.asarray(a.shape) - 256)
    return np.asarray(a[slices(start, start + 256)]), start, p - start


def export(output, local, start, volume=None):
    """Write at pitch two. An invalid vertex is the conventional XYZ triple -1."""
    ok = np.isfinite(local).all(-1)
    good = ok[1:, 1:] & ok[:-1, 1:] & ok[1:, :-1] & ok[:-1, :-1]
    if not good.any():
        raise ValueError("No complete output cells")
    xyz = np.where(ok[..., None], (local + start)[..., ::-1], -1).astype("<f4")
    bounds = [fn(xyz[ok], axis=0).tolist() for fn in (np.min, np.max)]
    meta = dict(format="tifxyz", type="seg", scale=[0.5, 0.5], uuid=str(uuid.uuid4()), bbox=bounds)
    if volume:
        meta["volume"] = volume
        meta["coordinates"] = dict(volume_uuid=str(volume), scale_factor=1.0)
    output.mkdir(parents=True, exist_ok=False)
    for k, t in enumerate("xyz"):
        tifffile.imwrite(output / (t + ".tif"), xyz[..., k], metadata=None)
    (output / "meta.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    return dict(vertices=int(ok.sum()), faces=int(good.sum()), shape=list(ok.shape))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Local uint8 ZYX scan or ink_volume review folder")
    parser.add_argument("output", type=Path, help="New TIFXYZ directory")
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument(
        "--xyz", type=float, nargs=3, metavar=("X", "Y", "Z"), help="Native voxel coordinates"
    )
    choice.add_argument("--peak", type=int, help="Rank from peaks.csv, starts at one")
    parser.add_argument("--volume-id", help="Optional ID of the matching CT in the local project")
    parser.add_argument("--align", action="store_true", help="Register neighboring CT depth profiles")
    args = parser.parse_args()
    if args.output.exists() or args.output.resolve().is_relative_to(args.input.resolve()):
        parser.error("Choose a new directory outside the input")
    raw, start, seed = read_box(args.input, args.xyz, args.peak)
    mesh = trace(raw, seed, align=args.align)
    summary = export(args.output, mesh, start, args.volume_id)
    summary.update(seed_xyz=(seed + start)[::-1].tolist(), origin_zyx=start.tolist())
    print(json.dumps(summary, allow_nan=False))


if __name__ == "__main__":
    main()
