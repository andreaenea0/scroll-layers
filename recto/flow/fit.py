"""Write a new TIFXYZ review copy of a fine-grid rectangular growth step."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import uuid

import numpy as np
import tifffile

from solve import correct
from volume import Volumes


def read(folder):
    meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
    for k in ("volume", "volume_id"):
        if meta.get(k) is not None and str(meta[k]) != "20250728140407":
            raise ValueError("Select the PHerc. 139 scan 20250728140407")
    scale = np.asarray(meta.get("scale"), dtype=float)
    if scale.shape != (2,) or not np.all(np.abs(scale - 9.362 / 47.46) < .008):
        raise ValueError("Use a grid at about 5.07 voxels per cell")
    channels = [tifffile.imread(folder / (k + ".tif")) for k in "xyz"]
    if any(a.ndim != 2 or a.dtype.kind != "f" or a.itemsize != 4 for a in channels):
        raise ValueError("Expected three float32 coordinate images")
    points = np.stack(channels, axis=-1).astype("<f4")
    keep = (points > 0).all(-1)
    if not np.isfinite(points).all() or not (keep | (points == -1).all(-1)).all():
        raise ValueError("Use positive coordinates or exactly (-1,-1,-1)")
    for f in folder.iterdir():
        if f.name.lower() in ("mask.tif", "mask.tiff", "growth_exclusions.tif", "growth_exclusions.tiff"):
            raise ValueError("Use unmasked rectangular input strips for this solver")
    return points, keep, meta


def region(known, proposed):
    """In the working orientation the proposal extends to the right."""
    if np.any(known & ~proposed):
        raise ValueError("A previously approved vertex is missing")
    rows, cols = np.where(proposed & ~known)
    if len(rows) == 0:
        raise ValueError("No new vertices")
    y0, y1 = int(rows.min()), int(rows.max()) + 1
    x0, x1 = int(cols.min()), int(cols.max()) + 1
    if len(rows) != (y1 - y0) * (x1 - x0):
        raise ValueError("The added strip must be a single filled rectangle")
    start = x0
    while start > 0 and x0 - start < 40 and known[y0:y1, start - 1].all():
        start -= 1
    if x0 - start < 4:
        raise ValueError("Check the edge and supply at least four complete approved columns")
    return np.s_[y0:y1, start:x1], x0 - start


def face_area(q):
    a, b = q[:-1, :-1], q[:-1, 1:]
    c, d = q[1:, 1:], q[1:, :-1]
    return np.stack((np.cross(b - a, c - a), np.cross(c - a, d - a)))


def refine(before, after, direction, sample):
    p, known, meta = before
    q, valid, second = after
    if (known.shape != valid.shape or not np.array_equal(q[known], p[known]) or
            not np.allclose(meta["scale"], second["scale"], rtol=0., atol=1e-6)):
        raise ValueError("Inputs must share a canvas and match every approved point")
    turns = {"right": 0, "down": 1, "left": 2, "up": 3}[direction]
    box, n = region(np.rot90(known, turns), np.rot90(valid, turns))
    output = q.copy()
    work = np.rot90(output, turns)[box]
    updated, report = correct(work, n, sample)
    u, v = face_area(work[:, n-1:].astype(float)), face_area(updated[:, n-1:].astype(float))
    report["nonpositive_face_dots"] = int(np.sum(np.sum(u * v, axis=-1) <= 0))
    work[:, n:] = updated[:, n:]
    if not np.array_equal(output[known], p[known]) or np.any(output[valid] <= 0):
        raise ValueError("Invalid output")
    shift = np.linalg.norm(output.astype(float) - q, axis=-1)
    focus = np.unravel_index(shift.argmax(), shift.shape)
    report.update(
        approved=int(known.sum()), adjusted=int((valid & ~known).sum()),
        edge=direction, approved_columns=n, largest_xyz=output[focus].tolist(),
        sha256=hashlib.sha256(output.tobytes()).hexdigest(),
    )
    return output, report


def write(folder, points, source, meta, report):
    valid = (points > 0).all(-1)
    height, width = valid.shape
    data = points[valid]
    header = dict(meta)
    header.update(
        uuid=str(uuid.uuid4()), type="seg", format="tifxyz",
        bbox=[data.min(0).tolist(), data.max(0).tolist()],
        tiff_dimensions=[width, height],
    )
    folder.mkdir(parents=True, exist_ok=False)
    target = folder / "review.tifxyz"
    target.mkdir()
    for i, key in enumerate("xyz"):
        tifffile.imwrite(target / (key + ".tif"), points[..., i],
                         byteorder="<", photometric="minisblack", metadata=None)
    for f in source.iterdir():
        if (f.is_file() and f.suffix.lower() in {".tif", ".tiff"} and
                f.name.lower() not in {"x.tif", "y.tif", "z.tif"}):
            shutil.copyfile(f, target / f.name)
    (target / "meta.json").write_text(json.dumps(header, indent=2) + "\n", encoding="utf-8")
    (folder / "result.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path, help="approved fine-grid TIFXYZ")
    parser.add_argument("after", type=Path, help="same canvas plus the proposed strip")
    parser.add_argument("edge", choices=("right", "down", "left", "up"))
    parser.add_argument("output", type=Path, help="new directory for the review copy")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--fetch", type=Path, metavar="CACHE", help="enable public S3 GET requests")
    group.add_argument("--offline", type=Path, metavar="CACHE", help="read only existing tiles")
    parser.add_argument("--m7", type=Path, help="complete M7 Zarr v2 root, optional")
    parser.add_argument("--ct", type=Path, help="complete raw CT Zarr v2 root, optional")
    args = parser.parse_args()
    if args.output.exists() or any(
        args.output.resolve().is_relative_to(src.resolve()) for src in (args.before, args.after)
    ):
        parser.error("Choose a new output directory outside both snapshots")
    before, after = read(args.before), read(args.after)
    grid = Volumes(args.fetch or args.offline, args.fetch is not None, args.m7, args.ct)
    points, report = refine(before, after, args.edge, grid.sample)
    report["tiles"] = {kind: len(keys) for kind, keys in grid.used.items()}
    write(args.output, points, args.after, after[2], report)
    print(json.dumps(report, indent=2))
    if report["nonpositive_face_dots"] or report["outside_profile"]:
        print("Check the proposed faces and large displacements at native CT resolution.")


if __name__ == "__main__":
    main()
