"""Choose an intact seven-point extension from two proposals on the same scan."""

import json
from itertools import combinations
from pathlib import Path
import numpy as np

from ._geometry import quadrilaterals
from .tifxyz import read_tifxyz, write_tifxyz


def _cells(xyz, valid):
    """Mark complete quads that pass the geometric span test."""
    xyz, valid = np.asarray(xyz), np.asarray(valid)
    if (valid.ndim != 2 or not (1 <= valid.shape[0] <= 13)
            or valid.shape[1] != 37 or xyz.shape != (*valid.shape, 3)
            or valid.dtype != np.bool_ or xyz.dtype.kind not in "iuf" or not valid[0].all()):
        raise ValueError("Expected 1 to 13 rows of 37 positions with an intact starter")
    if (not np.isfinite(xyz[valid]).all() or (xyz[valid] < 0.).any()
            or (xyz[valid] > 2**30).any() or (xyz[valid].max(axis=1) <= 0.).any()):
        raise ValueError("Invalid native XYZ coordinates")
    p = np.where(valid[..., None], xyz, -1.)
    good = quadrilaterals(valid)
    corners = p[:-1, :-1], p[:-1, 1:], p[1:, :-1], p[1:, 1:]
    for a, b in combinations(corners, 2):
        good &= np.linalg.norm(a-b, axis=2) < 54.
    return good


def central(xyz, valid):
    """Count complete quads 80–200 voxels ahead and 40–320 voxels across."""
    return int(_cells(xyz, valid)[4:10, 4:32].sum())


def entry_width(xyz, valid):
    """Minimum of the longest uninterrupted run on each of the first four rows.

    Measure in pitch-10 cells. The runs may shift laterally between rows.
    This is a screen for a narrow entry, not a proof of connectedness.
    """
    cells = _cells(xyz, valid)
    if len(cells) < 4:
        return 0
    # Successive missing cells, including sentinels, bound each run.
    spans = []
    for row in cells[:4]:
        gaps = np.flatnonzero(np.r_[True, ~row, True])
        spans.append(int(np.diff(gaps).max())-1)
    return min(spans)


def choose(count_first, count_extra, policy):
    """Return True to use the second proposal. Keep the first on a tie."""
    if not all(type(k) is int and 0 <= k <= 168 for k in (count_first, count_extra)):
        raise ValueError("Invalid central cell count")
    if policy == "rescue":
        return count_first == 0 and count_extra > 0
    if policy == "longer":
        return count_extra > count_first
    raise ValueError("Select rescue or longer")


def select(first, extra, *, policy="longer", min_width=0):
    """Return the chosen index (or None after a width veto) and both counts."""
    if type(min_width) is not int or not 0 <= min_width <= 36:
        raise ValueError("Choose a minimum width from 0 to 36")
    counts = [central(*grid) for grid in (first, extra)]
    if not np.allclose(first[0][0, ::6], extra[0][0, ::6], rtol=0., atol=.01):
        raise ValueError("The seven XYZ samples at the start disagree")
    winner = int(choose(*counts, policy))
    if min_width:
        widths = [entry_width(*grid) for grid in (first, extra)]
        if widths[winner] < min_width:
            winner = 1-winner if widths[1-winner] >= min_width else None
    return winner, tuple(counts)


def _read(path):
    x, valid, doc = read_tifxyz(path)
    if not np.allclose(doc["scale"], [.1, .05], rtol=0., atol=1e-8):
        raise ValueError("Expected TIFXYZ pitch 10 across, 20 forward")
    return (x, valid), doc


def _extend(args):
    from .cli import _spacing
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)
    if args.first:
        first, a = _read(args.first)
    else:
        with np.load(args.native_grid, allow_pickle=False) as g:
            first = (g["accepted_xyz"], g["accepted_ok"])
        a = {}
    second, b = _read(args.extra)
    winner, counts = select(first, second, policy=args.policy, min_width=args.min_width)
    record = dict(policy=args.policy, selected=None if winner is None else ("first", "extra")[winner],
                  first_central=counts[0], extra_central=counts[1])
    if args.min_width:
        record.update(first_width=entry_width(*first), extra_width=entry_width(*second),
                      min_width=args.min_width)
    traces = [m.get("trace", {}) for m in (a, b)]
    urls = {r["level0_url"] for r in traces if r.get("level0_url")}
    if len(urls) > 1:
        raise ValueError("Mismatched scan acquisitions")
    if all("advance_xyz" in r for r in traces):
        u, v = (np.asarray(r["advance_xyz"], dtype=float) for r in traces)
        if (u.shape != (7, 3) or v.shape != (7, 3) or not np.isfinite([u, v]).all()
                or ((u*v).sum(axis=1) <= 0.).any()):
            raise ValueError("Mismatched growth direction")
    spacing = _spacing(next(iter(urls), ""), args.voxel_um)
    for meta in (a, b):
        if "voxel_size_um" in meta:
            scale = _spacing("", meta["voxel_size_um"])
            if spacing is not None and not np.isclose(scale, spacing, rtol=0., atol=1e-6):
                raise ValueError("Mismatched scan spacing")
            spacing = scale
    if winner is None:
        print(json.dumps({**record, "reason": "Both proposals failed the entry width check"}))
        return 3
    x, mask = (first, second)[winner]
    if not quadrilaterals(mask).any():
        print(json.dumps({**record, "reason": "No complete face in the chosen proposal"}))
        return 3
    meta = {"choice": record}
    if traces[winner]:
        meta["trace"] = traces[winner]
    write_tifxyz(args.out, x, mask, pitch=(10., 20.), voxel_um=spacing, metadata=meta)
    print(json.dumps({**record, "surface": str(args.out)}))
    return 0


def add_proposals(subs):
    job = subs.add_parser("choose", help="choose an intact seven-point extension from two proposals")
    base = job.add_mutually_exclusive_group(required=True)
    base.add_argument("--first", type=Path, help="first TIFXYZ continuation")
    base.add_argument("--native-grid", type=Path, help="grid.npz from comparisons/native.py")
    job.add_argument("--extra", type=Path, required=True, help="second TIFXYZ continuation")
    job.add_argument("--policy", choices=("longer", "rescue"), default="longer")
    job.add_argument("--min-width", type=int, default=0,
                     help="minimum contiguous cells on each of the first four rows (0 to disable)")
    job.add_argument("--voxel-um", type=float, help="native micrometers per voxel")
    job.add_argument("--out", type=Path, required=True, help="new directory for geometry and mask only")
    job.set_defaults(fn=_extend)
