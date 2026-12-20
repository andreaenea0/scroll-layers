"""Check both PHerc. 1447 single-layer proposals on CT and a second model."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, label

from recto.winding.data import read_xyz, source_file
from recto.winding.evaluate import baselines
from recto.winding.physical import crossings
from recto.winding.solver import area_map, grid, inside

from .blocks import Grid, coordinates
from .input import Scan, measure, sample_gap

LAS = "PHerc1447/representations/predictions/lasagna/20250521151220-lasagna-20260419180421/"


def extra_field(cache, f):
    """Cosine convention as in villa/lasagna and sheet-ridge-audit."""
    cfg = json.loads(source_file(LAS + "PHerc1447.lasagna.json", cache, True).read_text())
    src = cfg["groups"]["cos"]
    if (
        cfg["source_to_base"] != 1
        or src["zarr"] != "PHerc1447_cos.ome.zarr/1"
        or src["scaledown"] != 1
    ):
        raise ValueError("Check Lasagna resolution")
    g = Grid(LAS + src["zarr"], cache)
    if g.shape != (12149, 4172, 4172) or g.n != 32:
        raise ValueError(g.shape)
    a = f["active"]
    span = f["span"][a]
    y, x = np.where(np.arange(-6.0, 86.0)[None, :] < (span[:, None] + 6.5))
    q = f["Q"][a].astype(float)
    d = f["N"][a].astype(float)
    positions = q[y] + d[y] * (x - 6)[:, None]
    V = np.full((len(q), 92), np.nan, dtype=np.float32)
    V[y, x] = coordinates(g, positions * 0.5, missing=np.nan) * (2 / 255.0) - 1
    return V


def alternatives(f, folder, vc, lo):
    q = baselines(f)
    for k in ["review", "supported"]:
        q[k] = read_xyz(folder / (k + ".tifxyz"))
    for i, k in ((lo, "out"), (lo + 2, "in")):
        q["vc_" + k] = read_xyz(vc / f"{i}-{k}-1.tifxyz")
    return q


def find_ridges(signal, span, offsets, hi, lo, clear=4.0, sigma=0.8, minwidth=0.0):
    """Test interior maxima with a low sample toward each flank."""
    gap = offsets[1] - offsets[0]
    x = offsets[None, :]
    if sigma > 0:
        y = gaussian_filter1d(signal, sigma / gap, axis=1, mode="nearest")
    else:
        y = signal
    void = (y < lo) & (x > 0) & (x < span[:, None])
    if minwidth > gap:
        from scipy.ndimage import minimum_filter1d

        void = (
            minimum_filter1d(void.astype(np.uint8), size=int(np.ceil(minwidth / gap)), axis=1) > 0
        )
    left = np.maximum.accumulate(void, axis=1)
    right = np.maximum.accumulate(void[:, ::-1], axis=1)[:, ::-1]
    high = (y >= hi) & (y >= np.roll(y, 1, 1)) & (y > np.roll(y, -1, 1))
    return high & (x >= clear) & (x <= span[:, None] - clear) & left & right


def hits(z, ridge, x, eps=3.0):
    return (ridge & (np.abs(x[None, :] - z[:, None]) <= eps)).any(1)


def whole_faces(f, mesh, hit, pitch):
    """Sum only faces with all four vertices passing and measure connected area."""
    keep = grid(f["active"], hit) & inside(mesh)
    q = np.where(keep[..., None], mesh, -1)
    v = area_map(q) * (pitch / 9.362) ** 2
    reg, count = label(v > 0)
    largest = np.bincount(reg.ravel(), weights=v.ravel())[1:]
    return [
        int((v > 0).sum()),
        round(float(v.sum()), 4),
        int(count),
        round(float(largest.max(initial=0)), 4),
    ]


def compare(f, q, R, L):
    a = f["active"]
    T = f["span"][a]
    P, D = f["Q"][a].astype(float), f["N"][a].astype(float)
    z = {k: crossings(P, D, T, Z) for k, Z in q.items()}
    X = np.arange(-6.0, 86.0)
    valid = (((X[None, :] < 0) | (X[None, :] > T[:, None])) | ((R > 0) & np.isfinite(L))).all(1)
    stats = dict(valid=int(valid.sum()), rays=len(T))
    raw = find_ridges(R, T, X, 90, 60)
    las = find_ridges(np.nan_to_num(L), T, X, 0.2, 0.0)
    stats["available"] = [int((valid & h.any(1)).sum()) for h in [raw, las]]
    paired = valid & (raw & las).any(1)
    stats["paired_same_sample"] = int(paired.sum())
    for k, d in z.items():
        good = valid & np.isfinite(d)
        r = hits(d, raw, X) & valid
        l = hits(d, las, X) & valid
        stats[k] = [int(good.sum()), int(r.sum()), int(l.sum()), int((r & l).sum())]
        if k in ["review", "supported"]:
            stats[k].extend([whole_faces(f, q[k], mask, 8.64) for mask in [r, l, r & l]])

    return stats


def example(args, lo):
    sc = Scan(1447, args.fetch, online=True, m7=args.m7)
    f, _, _ = measure(sc, lo, lo + 2, 1)
    q = alternatives(f, args.inner if lo == 58 else args.outer, args.vc, lo)
    R = sample_gap(dict(f), sc, 1, source="raw")["signal"][:, :92]
    L = extra_field(args.fetch, f)
    return compare(f, q, R, L)


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inner", type=Path, help="Single-sheet output between 58 and 60")
    parser.add_argument("outer", type=Path, help="Single-sheet output between 60 and 62")
    parser.add_argument("vc", type=Path, help="Native controls including single steps from 60")
    parser.add_argument("out", type=Path, help="New output directory")
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--m7", type=Path)
    return parser


def main():
    args = arguments().parse_args()
    args.out.mkdir(parents=True)
    for lo in (58, 60):
        stats = example(args, lo)
        (args.out / f"check-{lo}.json").write_text(
            json.dumps(stats, indent=2, allow_nan=False) + "\n"
        )
        print(json.dumps([lo, stats]))


if __name__ == "__main__":
    main()
