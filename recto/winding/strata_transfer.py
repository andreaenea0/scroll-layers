"""Evaluate a shared depth field on PHerc. 1203 with three guide budgets."""

import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from . import folio, folio_transfer as old, strata

BUDGETS = ((1, 96), (4, 96), (4, 48))


def sites(items, k, dx):
    iz = np.rint(np.linspace(0, 104, k + 1)).astype(int)
    ix = np.arange(0, len(old.X), dx)
    y = []
    for _, g, v, _ in items:
        y.append(np.where(v, g[..., 1], np.nan)[iz][:, ix])
    return iz, ix, y


def measurements(items, iz, ix, ys, grids):
    report = []
    ii, jj = np.indices(items[0][2].shape)
    for (name, g, valid, _), y, candidate in zip(items, ys, grids, strict=True):
        support = valid.copy()
        support[:10] = support[-10:] = False
        far = support.copy()
        for i, j in zip(*np.where(np.isfinite(y))):
            far &= (ii - iz[i]) ** 2 + (jj - ix[j]) ** 2 >= 100
        # Fallback at unavailable extra sites uses only four corners.
        c = [0, -1]
        plane = strata.interpolate(y[c][:, c], iz[c], ix[c], valid.shape)
        complete = np.where(np.isfinite(y), y, plane[iz][:, ix])
        a = strata.interpolate(complete, iz, ix, valid.shape)
        plain = candidate.copy()
        plain[..., 1] = a
        out = {}
        for label, grid in (("depth", candidate), ("linear", plain)):
            e = old.errors(g, grid[..., :2], old.PINS, old.PINS)
            out[label] = dict(interior=old.summary(e, support), far=old.summary(e, far))
        report.append(dict(id=name, marks=int(np.isfinite(y).sum()), **out))
    return report


def check(raw, meshes, lo, folder=None):
    items = list(old.inputs(meshes, lo))
    zs = np.arange(lo, lo + old.EDGE + 1, 4)
    if not items:
        raise ValueError("No matching reference")
    chart = None
    for k, dx in BUDGETS:
        iz, ix, y = sites(items, k, dx)
        x, z = old.X[ix], zs[iz]
        if chart is None:
            chart = strata.Chart(raw, x, z, y, old.BOX)
        strata.validate(x, z, y)
        chart.ix = ix
        chart.iz = iz
        grids = [chart.fit(r) for r in y]
        if folder is not None:
            xx, zz = np.meshgrid(x, z)
            table = np.stack([xx, zz, *y], -1).reshape(xx.size, -1)
            np.savetxt(folder / f"marks-{lo}-{xx.size}.csv", table, delimiter=",")
        rows = measurements(items, iz, ix, y, grids)
        for i, (r, g) in enumerate(zip(rows, grids)):
            r["grid"] = folio.inspect(g)
            r["max_mark_error"] = float(np.nanmax(abs(g[iz][:, ix, 1] - y[i])))
        yield dict(
            z=lo, budget=len(x) * len(z), bands=rows, order=strata.compare_order(grids, iz, ix)
        )


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("meshes", type=Path, help="Local copy of PHerc1203/segments/raw")
    p.add_argument("--save-marks", type=Path, help="Write the local replay CSVs to a new folder")
    args = p.parse_args()
    cv2.setNumThreads(1)
    if args.save_marks:
        args.save_marks.mkdir(parents=True, exist_ok=False)
    meshes = {i: old.load(args.meshes / ("auto_grown_" + i)) for i in old.IDS}
    data = source(args.scan)
    for lo in old.Z0:
        for report in check(data, meshes, lo, args.save_marks):
            print(json.dumps(report, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
