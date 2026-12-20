"""Generate one or three candidate windings. Read only the two supplied surfaces."""

import argparse
import json
from pathlib import Path
import time

import numpy as np

from recto.winding.data import save
from recto.winding.restore import inputs
from recto.winding.solver import describe, grid, make, peaks_along_ray, restore
from .input import SCANS, measure, scan
from .solver import count_peaks, surfaces


def controls(f):
    """Equally spaced and local M7 proposals on the identical input rays."""
    a = f["active"]
    t = f["span"][a]
    m, ok, _ = peaks_along_ray(f["signal"], t)
    x = f["steps"][None, :]
    proposals = {}
    for i in [1, 2, 3]:
        center = t * (i / 4)
        weight = (x - center[:, None]) / np.maximum(3, 0.115 * t[:, None])
        penalty = 60 * weight**2
        peak = np.where(ok, m - penalty, -10000).argmax(axis=1) - 6
        depth = np.where(ok.any(axis=1), peak, center)
        use = a & (f["span"] >= 8)
        proposals[f"uniform-{i}"] = make(f, grid(a, center), use)
        proposals[f"local-{i}"] = make(f, grid(a, depth), use)
    return proposals


def propose(f, missing, with_controls=False):
    peaks = count_peaks(f)
    rate = float(np.mean(peaks >= missing)) if len(peaks) else 0
    report = dict(
        rays=int(len(peaks)),
        peaks_histogram=np.bincount(peaks, minlength=missing + 1).tolist(),
        fraction_with_enough_peaks=rate,
        majority_support=bool(rate >= 0.5),
    )
    if missing == 1:
        review, strict, single = restore(f)
        if single["accepted"] != report["majority_support"]:
            raise ValueError("Inconsistent peak test")
        return {"review": review, "supported": strict}, report
    # In a specified-count experiment the requested stack is fitted even when
    # few profiles show all three peaks. Flag this condition in every report.
    candidates, conflicts = surfaces(f)
    report["colliding_profiles"] = conflicts
    out = {f"layer-{i}": q for i, q in enumerate(candidates, 1)}
    if with_controls:
        out.update(controls(f))
    return out, report


def trace(data, inner, outer, missing, folder, with_controls=False):
    folder = Path(folder)
    if folder.exists():
        raise FileExistsError(folder)
    started = time.monotonic()
    f, scale, receipt = measure(data, inner, outer, missing)
    grids, report = propose(f, missing, with_controls)
    report["inputs"] = receipt
    report["surfaces"] = {}
    folder.mkdir(parents=True)
    for name, q in grids.items():
        desc = describe(q, f["Q"])
        desc["cm2"] = round(float(area(q, data.pitch)), 5)
        desc["xyz_sha256"] = save(folder / (name + ".tifxyz"), q, scale, data.plan["volume"])
        report["surfaces"][name] = desc
    report["seconds"] = round(time.monotonic() - started, 2)
    path = folder / "report.json"
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return report


def area(q, pitch):
    from recto.winding.solver import area_map

    return float(area_map(q).sum()) * (pitch / 9.362) ** 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scroll", type=int, choices=SCANS)
    parser.add_argument("inner", type=int)
    parser.add_argument("outer", type=int)
    parser.add_argument("out", type=Path)
    parser.add_argument("--missing", type=int, choices=(1, 3), required=True)
    parser.add_argument("--controls", action="store_true", help="Save the two three-layer controls")
    inputs(parser)
    args = parser.parse_args()
    if args.controls and args.missing != 3:
        parser.error("--controls is available with --missing 3")
    data = scan(args)
    keys = data.plan["meshes"]
    if str(args.inner) not in keys or str(args.outer) not in keys or args.inner >= args.outer:
        parser.error("Choose two registered grids in increasing order")
    report = trace(data, args.inner, args.outer, args.missing, args.out, args.controls)
    if not report["majority_support"]:
        print("WARNING: fewer than half of the active rays support the requested count.")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
