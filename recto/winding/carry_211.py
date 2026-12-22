"""Reconstruct the PHerc. 211 development strip from one set of marks."""

import argparse
import hashlib
import json
from pathlib import Path
import cv2
import numpy as np
from . import carry, carry_controls, folio, folio_211 as f, folio_inputs as data, folio_read


def geometry(scan, mesh):
    row = 52
    z = f.ZS[row]
    xy = f.section(mesh, z, f.COLUMNS)[:, :2]
    w = folio.Window(scan, xy[None], f.ZS, f.BOX)
    first, knots, miss = carry.seed(w, xy, row)
    tensor = folio.field(w)
    velocity = carry.motion(w, tensor)
    flow = carry_controls.optical(w)
    for name, q, final, side in carry_controls.methods(
        w, first, knots, row, tensor, velocity, flow
    ):
        if not (carry.usable(w, q) & carry.usable(w, final)).all():
            raise ValueError(f"{name} reached CT margin")
        yield name, folio.global_grid(w, final), dict(
            guide_row=row,
            guide_columns=knots.tolist(),
            contrast_direction=int(side),
            max_mark_error=float(abs(final[row, knots] + w.lo - xy).max()),
            review_arcs=np.where(miss > 32)[0].tolist(),
        )


def evaluate(mesh, grid, info, columns=f.COLUMNS):
    ref = np.stack([f.section(mesh, z, f.COLS) for z in f.ZS])
    report, u, d = f.compare(ref, grid, np.asarray(info["guide_columns"]), columns)
    row = info["guide_row"]
    valid = np.isfinite(ref).all(-1)
    margin = np.abs(f.ZS - f.ZS[row])[:, None]
    far = valid & (margin >= 40)
    edge = valid & (margin >= 160)
    summary = dict(
        grid=report["grid"],
        all=report["all"],
        far=f.folio_transfer.summary(d, far),
        edge=f.folio_transfer.summary(d, edge),
        mark_error=info["max_mark_error"],
        **carry.check_rows(grid),
    )
    return summary, ref, u, d


def assess_ink(scan, grid, ref, u, d, images, reader):
    ct = folio_read.layers(scan, grid)
    digest = hashlib.sha256(np.ascontiguousarray(ct)).hexdigest()
    pred = folio_read.predict(ct, reader)
    scores = f.ink_metrics(ref, u, d, pred, images)
    isolated = ref.copy()
    isolated[abs(f.ZS - f.ZS[52]) < 40] = np.nan
    away = f.ink_metrics(isolated, u, d, pred, images)
    for key in scores:
        scores[key]["away"] = away[key]["overall"]
    return dict(input_sha256=digest, missing_samples=int(np.count_nonzero(ct == 0)), ink=scores)


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, help="Local directory prepared by folio_inputs")
    p.add_argument("output", type=Path, help="New output directory")
    p.add_argument("--weights", type=Path, help="Optional pinned Argus v3 weights")
    args = p.parse_args()
    cv2.setNumThreads(1)
    data.prepare(args.folder)
    scan = source(args.folder / "local.zarr")
    seg = args.folder / "segment"
    mesh = np.stack(
        [f.checked(seg / data.GRID / (c + ".tif"), h) for c, h in zip("xyz", f.MESH_HASH)], -1
    )
    args.output.mkdir(parents=True, exist_ok=False)
    xy = f.section(mesh, f.ZS[52], f.COLUMNS)[:, :2]
    np.savetxt(
        args.output / "one.csv", np.column_stack([xy, np.full(len(xy), f.ZS[52])]), delimiter=","
    )
    for name, grid, info in geometry(scan, mesh):
        dest = args.output / (name + ".tifxyz")
        folio.export(dest, grid, "20250821151803", info)
        result, ref, u, d = evaluate(mesh, grid, info)
        print(json.dumps(dict(method=name, **result), allow_nan=False), flush=True)
    if args.weights:
        import tifffile
        from .ink_argus import reader

        net = reader(args.weights, threads=1)
        images = {
            k: f.checked(seg / "ink-detection" / (f.PREFIX + suffix + ".tif"), h)
            for k, (suffix, h) in f.SCORES.items()
        }
        for name in ("copy", "normal", "farneback", "carry"):
            dest = args.output / (name + ".tifxyz")
            grid = np.stack([tifffile.imread(dest / (c + ".tif")) for c in "xyz"], -1)
            info = json.loads((dest / "trace.json").read_bytes())
            _, ref, u, d = evaluate(mesh, grid, info)
            ink = assess_ink(scan, grid, ref, u, d, images, net)
            print(json.dumps(dict(method=name, **ink), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
