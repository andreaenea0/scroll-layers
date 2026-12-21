"""Follow two XYZ marks through a short apparent contact in a local CT scan.

The first mark should be the inner layer and the second the outer layer. The
travel vector points toward the far end of the contact. All vectors are XYZ.
"""

import argparse
import csv
import json
from pathlib import Path
import uuid
import numpy as np
from scipy import ndimage as ndi

from .ribbon import track_ct


def unit(v):
    scale = np.linalg.norm(v)
    if not np.isfinite(scale) or scale < 1e-6:
        raise ValueError("Degenerate direction")
    return v / scale


def straight(volume, inner, outer, travel, origin=(0, 0, 0), length=144, radius=64):
    """Make an orthogonal local frame, sampling a small bounding box at unit pitch."""
    inner, outer, travel, origin = (np.asarray(a, float) for a in (inner, outer, travel, origin))
    if any(v.shape != (3,) or not np.isfinite(v).all() for v in (inner, outer, travel, origin)):
        raise ValueError("Expected finite XYZ vectors")
    if len(volume.shape) != 3 or volume.dtype != np.uint8:
        raise ValueError("Expected uint8 ZYX")
    if length < 3 or radius < 5:
        raise ValueError("Increase length and depth radius")
    start = (inner + outer) / 2
    normal = unit(outer - inner)
    gap = np.linalg.norm(outer - inner)
    if not 2.0 <= gap <= 2 * (radius - 4):
        raise ValueError("Check mark spacing or increase radius")
    step = unit(travel - normal * np.dot(normal, travel))
    cross = np.cross(normal, step)
    grid = (
        start
        + step * np.arange(length + 1)[:, None, None]
        + normal * np.arange(-radius, radius + 1)[None, :, None]
    )
    return resample(volume, grid, origin, cross), radius + np.array([-0.5, 0.5]) * gap, grid


def between(volume, first, last, origin=(0, 0, 0), radius=64):
    """Use the line between each ordered pair of marks as a profile direction."""
    p = np.asarray([first, last], float)
    origin = np.asarray(origin, float)
    if (
        p.shape != (2, 2, 3)
        or origin.shape != (3,)
        or not np.isfinite(p).all()
        or not np.isfinite(origin).all()
    ):
        raise ValueError("Check four XYZ marks and volume origin")
    if len(volume.shape) != 3 or volume.dtype != np.uint8:
        raise ValueError("Expected uint8 ZYX")
    center = p.mean(1)
    axis = p[:, 1] - p[:, 0]
    gap = np.linalg.norm(axis, axis=1)
    if gap.min() < 2.0 or gap.max() > 2 * (radius - 4):
        raise ValueError("Check gap or increase depth radius")
    axis /= gap[:, None]
    length = int(np.rint(np.linalg.norm(center[1] - center[0])))
    if length < 3 or np.dot(axis[0], axis[1]) < 0.5:
        raise ValueError(
            "Check that both pairs are ordered from inner to outer along a short contact"
        )
    t = np.linspace(0, 1, length + 1)[:, None]
    c = (1.0 - t) * center[0] + t * center[1]
    normal = (1.0 - t) * axis[0] + t * axis[1]
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    along = unit(center[1] - center[0])
    if np.max(abs(normal @ along)) > 0.75:
        raise ValueError("Reorient both pairs across the layers")
    cross = unit(np.cross(unit(axis.mean(0)), along))
    grid = c[:, None] + normal[:, None] * np.arange(-radius, radius + 1)[None, :, None]
    if np.min(np.diff(grid, axis=0) @ along) <= 0.0:
        raise ValueError("The sampling fan folds. Reduce radius or align the marks.")
    marks = radius + gap[:, None] * np.array([-0.5, 0.5])
    return resample(volume, grid, origin, cross), marks[0], marks[1], grid


def resample(volume, grid, origin, cross):
    p = grid - origin
    lo = np.floor(p.min(axis=(0, 1)) - 4 * np.abs(cross)).astype(int)
    hi = np.ceil(p.max(axis=(0, 1)) + 4 * np.abs(cross)).astype(int)
    if np.any(lo < 0) or np.any(hi >= np.array(volume.shape[::-1])):
        raise ValueError("Strip leaves the CT volume. Check origin or reduce length or radius.")
    raw = np.asarray(volume[tuple(slice(a, b + 1) for a, b in zip(lo[::-1], hi[::-1]))])
    stack = []
    for j in range(-4, 5):
        q = (p - lo + j * cross)[..., ::-1].transpose(2, 0, 1)
        stack.append(ndi.map_coordinates(raw, q, order=1, output=np.float32, mode="nearest"))
    return np.stack(stack)


def from_cache(root, case, both_ends=False):
    """Reconstruct the curved CT chart for a local benchmark example."""
    from .ribbon_cases import tasks

    j, site, reverse = case
    with np.load(Path(root) / f"cuts{j:02d}.npz") as f:
        hits = np.flatnonzero(np.all(f["index"] == case, axis=1))
        if len(hits) != 1:
            raise ValueError("Unknown example index")
        i = hits[0]
        for key, grid, start, _ in tasks(Path(root), [j]):
            if key == (j, site, reverse):
                if not np.allclose(start, f["start"][i]):
                    raise ValueError("Check cached strip")
                if both_ends:
                    return f["strips"][i], start, f["truth"][i, -1], grid
                return f["strips"][i], start, grid
    raise ValueError("Example no longer present in source list")


def coordinates(grid, tracks):
    """Map two depth indices per step back to XYZ by interpolation along each profile."""
    if (
        not np.isfinite(tracks).all()
        or np.min(tracks) < -1.0e-5
        or np.max(tracks) > grid.shape[1] - 1 + 1.0e-5
    ):
        raise ValueError("The pair left the chart")
    d = np.clip(tracks, 0, grid.shape[1] - 1)
    i = np.minimum(d.astype(int), grid.shape[1] - 2)
    a = np.arange(len(grid))[:, None]
    return grid[a, i] + (grid[a, i + 1] - grid[a, i]) * (d - i)[..., None]


def export(out, xyz, tracks, std, every, scale=1.0):
    """Export two ordered VC3D point collections and one dense CSV for inspection."""
    if every < 1 or not np.isfinite(scale) or scale <= 0:
        raise ValueError("Check stride or scale")
    if not np.isfinite(xyz).all():
        raise ValueError("Invalid XYZ locations")
    out.mkdir(parents=True, exist_ok=False)
    collections = {}
    with (out / "tracks.csv").open("x", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(["step", "side", "x", "y", "z", "depth_index", "correction_sd"])
        for j, (label, color) in enumerate(
            [("inner", [1.0, 0.51, 0.03]), ("outer", [0.1, 0.78, 1.0])]
        ):
            points = {}
            for i, point in enumerate(xyz[:, j] * scale):
                writer.writerow([i, label, *point.tolist(), tracks[i, j], std[i, j]])
                if i % every == 0 or i == len(xyz) - 1:
                    points[str(1 + i + j * len(xyz))] = dict(
                        p=point.tolist(), creation_time=0, wind_a=None
                    )
            collections[str(j + 1)] = dict(
                uuid=str(uuid.uuid4()),
                name=f"Ribbon {label}",
                points=points,
                metadata=dict(winding_is_absolute=False),
                color=color,
            )
    doc = dict(vc_pointcollections_json_version="1", collections=collections)
    (out / "review.json").write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")


def load_scan(path):
    if path.suffix == ".npy":
        return np.load(path, mmap_mode="r")
    import zarr

    return zarr.open_array(str(path), mode="r")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path, help="Local .npy or Zarr array, or a cache if --case is used"
    )
    parser.add_argument("out", type=Path, help="New output directory")
    parser.add_argument("--case", nargs=3, type=int, metavar=("SECTION", "SITE", "REVERSE"))
    parser.add_argument(
        "--both-ends", action="store_true", help="Use both endpoint pairs from a cached case"
    )
    for name in ("inner", "outer", "travel", "end-inner", "end-outer"):
        parser.add_argument("--" + name, type=float, nargs=3, metavar=("X", "Y", "Z"))
    parser.add_argument("--origin", type=float, nargs=3, default=[0, 0, 0])
    parser.add_argument("--length", type=int, default=144, help="Travel in voxels")
    parser.add_argument("--radius", type=int, default=64, help="Half-width in profile voxels")
    center = parser.add_mutually_exclusive_group()
    center.add_argument(
        "--center", type=float, default=0.5, help="Fraction along the trace closest to contact"
    )
    center.add_argument("--no-center", action="store_true")
    parser.add_argument("--every", type=int, default=4, help="Point collection spacing in steps")
    parser.add_argument(
        "--scale", type=float, default=1.0, help="Multiply exported XYZ by this factor"
    )
    a = parser.parse_args()
    marks = [a.inner, a.outer, a.travel]
    end = None
    more = [a.end_inner, a.end_outer]
    if a.case is not None:
        if (
            any(v is not None for v in marks + more)
            or a.origin != [0, 0, 0]
            or a.length != 144
            or a.radius != 64
        ):
            parser.error("Cached examples use fixed input geometry")
        if a.both_ends:
            strip, start, end, grid = from_cache(a.input, a.case, both_ends=True)
        else:
            strip, start, grid = from_cache(a.input, a.case)
    elif a.both_ends:
        parser.error("--both-ends requires --case")
    elif any(x is not None for x in more):
        if a.travel is not None or a.length != 144 or any(x is None for x in marks[:2] + more):
            parser.error("Provide both pairs without --travel or --length")
        strip, start, end, grid = between(load_scan(a.input), marks[:2], more, a.origin, a.radius)
    else:
        if any(v is None for v in marks):
            parser.error("Provide --inner, --outer and --travel")
        strip, start, grid = straight(load_scan(a.input), *marks, a.origin, a.length, a.radius)
    where = None if a.no_center else a.center
    if end is None:
        path, info = track_ct(strip, start, center=where, details=True)
    else:
        from .ribbon_span import track_span

        path, info = track_span(strip, start, end, center=where, details=True)
    xyz = coordinates(grid, path)
    export(a.out, xyz, path, info["std"], a.every, a.scale)
    print(f"Two proposals of {len(path)} points each. Review against CT before accepting.")


if __name__ == "__main__":
    main()
