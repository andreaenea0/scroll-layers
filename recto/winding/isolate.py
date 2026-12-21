"""Isolate a reviewable part of the full M7 trace on PHerc. 139."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .chart_reader import CHART, REPLAY, load
from .polar import quads
from .solver import incident
from .unroll import connected, export, largest, measure, stats

BOUND = {
    CHART: "01470934f54d395ec74bc803ce414a75e59b2fc594fb14c21449409a43bd32c5",
    REPLAY: "30f88bd884397982b73cd3b9803420f1f478e06d0b1e0bc67c5fb5274bd318be",
}


def select(x, z0, start, ctr, bound, threshold=4):
    lower = np.load(bound, mmap_mode="r", allow_pickle=False)
    if (
        lower.shape != (len(x) - 1, x.shape[1] - 1)
        or hashlib.sha256(memoryview(lower)).hexdigest()
        != BOUND[hashlib.sha256(memoryview(x)).hexdigest()]
    ):
        raise ValueError("Check full five-source clearance")
    accepted = lower > threshold * 1024
    main, n = largest(accepted)
    del accepted
    # Crop with both endpoints of the last row/column of cells present.
    r = np.flatnonzero(main.any(axis=1))
    c = np.flatnonzero(main.any(axis=0))
    i, j = int(r[0]), int(r[-1] + 1)
    a, b = int(c[0]), int(c[-1] + 1)
    cells = main[i:j, a:b].copy()
    del main
    x = x[i : j + 1, a : b + 1].copy()
    keep = incident(cells)
    # A vertex-only mask can reintroduce a cell vetoed by the distance bound.
    extra = quads(keep) & ~cells
    keep[:-1, :-1] &= ~extra
    rep = dict(
        original_components=n,
        original_cells=int(cells.sum()),
        induced_extra=int(extra.sum()),
        threshold=threshold,
    )
    keep, retained = connected(keep, rep)
    if (
        np.any(retained & ~cells)
        or not np.array_equal(quads(keep), retained)
        or (x[keep] <= 0).any()
    ):
        raise ValueError("Invalid output mask")
    x[~keep] = -1
    rep["min_bound_vox"] = float(lower[i:j, a:b][retained].min()) / 1024.0
    return (x, z0 + i * 2, start + a, ctr), rep


def discard(x, z0, start, ctr, cut):
    if cut == "contact":
        x[(5044 - z0) // 2 : (5184 - z0) // 2, 5450:5651] = -1
    elif cut == "sector":
        x[(4992 - z0) // 2 : (5184 - z0) // 2, 1595:5651] = -1
    elif cut == "prefix":
        x = x[:, 5651:].copy()
        start += 5651
    else:
        raise ValueError(cut)
    rep = dict(cut=cut)
    keep, _ = connected(x > 0, rep)
    x[~keep] = -1
    return (x, z0, start, ctr), rep


def save(path, chart, report, tifxyz):
    x, z0, start, ctr = chart
    faces = quads(x > 0)
    area, cosine = measure(x, faces)
    report.update(
        stats(faces),
        shape=list(x.shape),
        z0=z0,
        start=start,
        vertices=int((x > 0).sum()),
        area_cm2=area,
        min_cosine=cosine,
        radius2_sha256=hashlib.sha256(memoryview(x)).hexdigest(),
    )
    path.mkdir(parents=True)
    np.savez_compressed(path / "chart.npz", radius2=x, z0=z0, start=start, ctr=ctr)
    if tifxyz:
        report["xyz_sha256"] = export(path / "candidate.tifxyz", x, z0, start, ctr)
    result = json.dumps(report, indent=2, allow_nan=False)
    (path / "report.json").write_text(result + "\n", encoding="utf-8")
    print(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart", type=Path)
    parser.add_argument("out", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--bound", type=Path, help="Use the largest separated patch in inventory/bound.npy"
    )
    mode.add_argument(
        "--cut", choices=["contact", "sector", "prefix"], help="Exclude part of the disputed fork"
    )
    parser.add_argument(
        "--threshold", type=int, choices=[4, 8], help="For --bound only, default 4 voxels"
    )
    parser.add_argument("--tifxyz", action="store_true")
    args = parser.parse_args()
    if args.out.exists() or (args.cut and args.threshold):
        parser.error("Use a new folder. Only --bound expects a threshold.")
    source = load(args.chart)
    digest = hashlib.sha256(memoryview(source[0])).hexdigest()
    chart, report = (
        select(*source, args.bound, args.threshold or 4)
        if args.bound
        else discard(*source, args.cut)
    )
    report["source_sha256"] = digest
    del source
    save(args.out, chart, report, args.tifxyz)


if __name__ == "__main__":
    main()
