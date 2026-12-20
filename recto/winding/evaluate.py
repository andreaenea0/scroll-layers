"""Evaluate the frozen winding-removal tests with a separate reference pass."""

import argparse
import ctypes
import json
from pathlib import Path
import numpy as np

from .data import PLAN, measure, save, source_mesh, read_xyz, sha
from .restore import inputs, dataset
from .solver import inside, grid, make, peaks_along_ray, restore, area_map


def distances(points, surface):
    """Minimum distances to either triangle of any complete quad."""
    points = np.ascontiguousarray(points, dtype=np.float64)
    surface = np.ascontiguousarray(surface, dtype=np.float64)
    if (
        points.ndim != 2
        or surface.ndim != 3
        or points.shape[-1] != 3
        or surface.shape[-1] != 3
        or not np.isfinite(points).all()
        or not np.isfinite(surface).all()
    ):
        raise ValueError("Invalid coordinates for distance test")
    out = np.empty(len(points), dtype=np.float64)
    fn = ctypes.CDLL(str(Path(__file__).with_name("distance.so").resolve())).distances
    n, ptr = ctypes.c_int, ctypes.c_void_p
    fn.argtypes = [n, ptr, ptr, n, n, ptr]
    fn.restype = n
    err = fn(
        len(points), points.ctypes.data, surface.ctypes.data, *surface.shape[:2], out.ctypes.data
    )
    if err:
        raise RuntimeError("Triangle search failed")
    return out


def one_way(a, b):
    d = distances(a[inside(a)], b)
    med = float(np.median(d)) if len(d) else np.inf
    return dict(
        n=len(d),
        within2=int((d <= 2).sum()),
        within4=int((d <= 4).sum()),
        median=med if np.isfinite(med) else None,
    )


def score(ref, candidate):
    a = one_way(ref, candidate)
    b = one_way(candidate, ref)
    r = a["within2"] / max(1, a["n"])
    p = b["within2"] / max(1, b["n"])
    return dict(
        reference=a,
        proposal=b,
        recall2=r,
        precision2=p,
        f1=2 * r * p / (r + p) if r + p else 0,
        cm2=float(area_map(candidate).sum()),
        xyz_sha256=sha(candidate),
    )


def baselines(f):
    """Use the same rays with no spatial support or filtering of cells."""
    a = f["active"]
    t = f["span"][a]
    use = a & (f["span"] >= 8.0)
    sig = f["signal"]
    m, ok, _ = peaks_along_ray(sig, t)
    x = np.arange(sig.shape[1])[None, :] - 6
    penalty = 60 * ((x - 0.5 * t[:, None]) / np.maximum(3.0, 0.23 * t[:, None])) ** 2
    best = np.where(ok, m - penalty, -10000.0).argmax(-1) - 6
    z = np.where(ok.any(axis=1), best, 0.5 * t)
    return dict(midpoint=make(f, 0.5 * f["span"], use), local=make(f, grid(a, z), use))


def evaluate(lo, hi, volumes, folder, vc=None, negative=False):
    """Predict and save before reading a reference. Negatives have no target."""
    folder = Path(folder)
    folder.mkdir(parents=True)
    f, scale = measure(lo, hi, volumes)
    review, supported, report = restore(f)
    report.update(inner=lo, outer=hi, negative=negative)
    pred = dict(review=review, supported=supported)
    if not negative:
        pred.update(baselines(f))
    for label, q in pred.items():
        save(folder / (label + ".tifxyz"), q, scale)
    if not negative:
        if vc:
            for i, side in ((lo, "out"), (hi, "in")):
                pred["vc_" + side] = read_xyz(Path(vc) / f"{i}-{side}-d")
        ref, _ = source_mesh(lo + 1, volumes)
        report["scores"] = {k: score(ref, q) for k, q in pred.items()}
    text = json.dumps(report, indent=2, allow_nan=False)
    (folder / "scores.json").write_text(text + "\n", encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("split", choices=["development", "test", "negative"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--vc", type=Path, help="Directory with the two sets of VC3D runs")
    inputs(parser)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    negative = args.split == "negative"
    for i in PLAN["evaluation"][args.split]:
        lo, hi = i if negative else i - 1, i + 1
        report = evaluate(lo, hi, dataset(args), args.out / str(i), args.vc, negative)
        print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()
