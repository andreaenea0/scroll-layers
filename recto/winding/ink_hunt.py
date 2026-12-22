"""Rank candidate papyrus sheets in a raw 256³ CT crop and write editable TIFXYZ grids."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from .ink_cube import InkCube
from .ink_trace import anchored, coarse, export


def sample(field):
    """Keep local evidence at four-voxel pitch for voting. Zero encodes missing."""
    chart = field.leaves
    lo = int(np.floor(chart.phi.min() / 4)) - 2
    hi = int(np.ceil(chart.phi.max() / 4)) + 3
    seq = np.arange(lo, hi)
    scores = np.zeros((len(seq), *chart.lo.shape), dtype="u1")
    row, col = np.indices(chart.lo.shape) * 4
    for slot, k in enumerate(seq):
        sheet = field.sheet(int(k))
        if sheet is None:
            continue
        origin, s = sheet
        h, w = s.shape
        mask = s > 0
        den = ndi.gaussian_filter(mask.astype("f"), 2.0)
        values = ndi.gaussian_filter(s.astype("f"), 2.0) / np.maximum(den, 1e-8)
        iy, ix = row - origin[0], col - origin[1]
        ok = (iy >= 0) & (ix >= 0) & (iy < h) & (ix < w)
        yy, xx = np.where(ok)
        pos = (iy[yy, xx], ix[yy, xx])
        scores[slot, yy, xx] = np.where(den[pos] >= 0.75, np.rint(values[pos] * 254) + 1, 0).astype(
            "u1"
        )
    return scores, seq


def observations(chart, wide, scores, seq):
    """Project the reader's fine chart into the trace chart. Use a 16-voxel rim."""
    ps = []
    ss = []
    for frame, slot in zip(scores, seq, strict=True):
        iy, ix = np.where(frame >= 27)
        if not len(iy):
            continue
        z, ok = chart.heights(float(slot * 4))
        pos = chart.base[iy, ix] + chart.ax[2] * z[iy, ix, None]
        mask = ok[iy, ix] & (np.min(np.minimum(pos, 255 - pos), axis=1) >= 16)
        ps.append(pos[mask])
        ss.append((frame[iy, ix][mask].astype("f") - 1) / 254)
    if not ps or not any(len(p) for p in ps):
        return np.empty((0, 3)), np.empty(0), np.empty(0)
    p = np.vstack(ps)
    return p, np.concatenate(ss), wide.coords(p)[1].astype(float)


def weights(p, s):
    return s**2 * np.exp(-0.5 * np.square(p - 127.5).sum(-1) / 76**2)


def modes(p, s, d, limit=3):
    """Vote at unit pitch and smooth the depth histogram to pool nearby evidence."""
    if not len(d):
        return []
    k = int(max(256, np.ceil(np.abs(d).max()) + 12))
    h = np.floor(d).astype(int)
    u = d - h
    w = weights(p, s)
    hist = np.bincount(h + k, w * (1 - u), 2 * k + 1) + np.bincount(h + k + 1, w * u, 2 * k + 1)
    support = ndi.gaussian_filter1d(hist, 3)
    locs = np.where((support == ndi.maximum_filter1d(support, 7)) & (support > 0))[0]
    best = list(locs[np.argsort(-support[locs], kind="stable")])
    ranked = best + list(np.argsort(-support, kind="stable"))
    out = []
    for i in ranked:
        if support[i] <= 0:
            break
        if all(abs(float(i - k - prev)) >= 12 for prev in out):
            out.append(int(i) - k)
            if len(out) == limit:
                break
    return out


def mark(chart, lev, p, s, d):
    """Take a response near this mode, then put the mark on the mode itself."""
    j = np.argmax(s * np.exp(-np.sum((p - 127.5) ** 2, axis=1) / 14400 - (d - lev) ** 2 / 10))
    seed = p[j].astype(float).copy()
    for _ in range(3):
        seed += np.clip(float(lev - chart.coords(seed[None, :])[1][0]), -6, 6) * chart.ax[2]
    return np.clip(seed, 1, 254)


def propose(chart, scores, seq, limit=3):
    wide = coarse(chart)
    p, s, d = observations(chart, wide, scores, seq)
    for rank, lev in enumerate(modes(p, s, d, limit), 1):
        point = mark(wide, lev, p, s, d)
        yield rank, point, anchored(wide, point)


def write(out, candidates, origin, volume=None, raw=None):
    out.mkdir(parents=True, exist_ok=False)
    proposals = []
    for rank, seed, mesh in candidates:
        file = f"rank-{rank:02d}.tifxyz"
        row = dict(rank=rank, xyz=(seed + origin)[::-1].tolist())
        if np.isfinite(mesh).all(axis=-1).any():
            row.update(file=file, **export(out / file, mesh, origin, volume))
        else:
            row.update(file=None, vertices=0, faces=0)
        proposals.append(row)
    result = dict(origin_zyx=origin.tolist(), proposals=proposals)
    if raw is not None:
        result["raw_sha256"] = hashlib.sha256(np.ascontiguousarray(raw)).hexdigest()
    (out / "candidates.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result


def main():
    from .ink_argus import reader
    from .ink_region import source, slices
    from .ink_volume import export as save_review

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Raw uint8 ZYX NumPy file or local Zarr scan")
    parser.add_argument("output", type=Path, help="New output folder")
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--fetch-weights", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--reread-v4", type=Path, help="Reader V4 weights for local maps per grid")
    parser.add_argument("--first", choices=["vote", "agreement", "reader_support", "ridges"], default="vote",
                        help="Ridges selects just one grid. Agreement and reader_support need --reread-v4.")
    parser.add_argument(
        "--origin-zyx",
        type=int,
        nargs=3,
        default=[0, 0, 0],
        help="Native index of crop start. Only offsets output for a 256³ input",
    )
    parser.add_argument("--volume-id")
    parser.add_argument("--limit", type=int, default=3)
    parser.add_argument(
        "--review",
        type=float,
        metavar="PITCH_UM",
        help="Also write an ink_volume review at this voxel pitch in micrometers",
    )
    parser.add_argument("--fp32", action="store_true", help="Use float32 on CPUs without fast bfloat16")
    args = parser.parse_args()
    if (
        args.output.exists()
        or min(args.origin_zyx) < 0
        or not 1 <= args.limit <= 20
        or args.threads < 1
    ):
        parser.error(
            "Choose a new folder, nonnegative origin, positive thread count and 1 to 20 candidates"
        )
    if args.review is not None and not 0 < args.review < np.inf:
        parser.error("Choose a positive pitch")
    if args.first in ("agreement", "reader_support") and args.reread_v4 is None:
        parser.error("Use --reread-v4 to rerank the proposed surfaces")
    origin = np.asarray(args.origin_zyx)
    scan = source(args.input)
    start = np.zeros(3, dtype=int) if tuple(scan.shape) == (256,) * 3 else origin
    raw = np.asarray(scan[slices(start, start + 256)])
    if raw.shape != (256,) * 3 or raw.min() == raw.max():
        parser.error("Choose a nonconstant 256³ uint8 crop within the scan")
    model = reader(args.weights, fetch=args.fetch_weights, threads=args.threads, fp32=args.fp32)
    field = InkCube(raw, None, model)
    scores, seq = sample(field)
    if args.first == "ridges":
        from .ink_ridges import first

        pick = first(field.leaves, scores, seq)
        candidates = [] if pick is None else [(1, *pick)]
    else:
        candidates = propose(field.leaves, scores, seq, args.limit)
    if args.reread_v4:
        from . import ink_reread

        check = ink_reread.v4(args.reread_v4, args.fetch_weights, args.threads)
        rows = ink_reread.review(field, candidates, check, origin)
        if args.first != "ridges":
            rows = ink_reread.order(rows, args.first)
        candidates = ((i, row[1], row[2]) for i, row in enumerate(rows, 1))
    result = write(args.output, candidates, origin, args.volume_id, raw)
    if args.reread_v4:
        ink_reread.export(args.output / "readings", rows, ridges=args.first == "ridges")
    if args.review is not None:
        result["review_points"] = save_review(
            args.output / "review", raw, field.dense(), origin, args.review
        )
    print(json.dumps(result))


if __name__ == "__main__":
    main()
