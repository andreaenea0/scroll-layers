# SPDX-License-Identifier: MIT
"""Compare sparse contour reconstruction on the PHerc. 211 development strip."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
import tifffile
from . import geodesic, carry_211, carry, folio, folio_211 as f, folio_inputs as data

# Ten of the earlier 28 marks. The reference mesh informed this selection.
COLS = f.COLUMNS[[0, 1, 2, 4, 6, 14, 19, 24, 25, 27]]
NAMES = ("carry", "local", "aligned")


def geometry(scan, xy):
    row = 52
    w = folio.Window(scan, xy[None], f.ZS, f.BOX)
    vel = carry.motion(w)
    for name in NAMES:
        if name == "carry":
            first, knots, _ = carry.seed(w, xy, row)
        else:
            if name == "local":
                z = f.ZS[row]
                line = w.edge(z, sigma=1.5, blur=8)
                img = np.mean(
                    np.stack([w.read(z + i) for i in range(-4, 5)]), axis=0, dtype=np.float32
                )
                charts = (line, cv2.GaussianBlur(img, (0, 0), 1.25))
            else:
                charts = geodesic.field(w, vel, row)
            first, knots = geodesic.connect(charts, xy - w.lo)
        grid, info = geodesic.finish(w, vel, xy, row, first, knots)
        yield name, grid, info


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, help="Local directory prepared by folio_inputs")
    p.add_argument("output", type=Path, help="New output directory")
    p.add_argument("--weights", type=Path, help="Optional pinned Argus v3 weights")
    args = p.parse_args()
    cv2.setNumThreads(1)
    if args.output.exists():
        p.error("Use a new folder")
    data.prepare(args.folder)
    scan = source(args.folder / "local.zarr")
    seg = args.folder / "segment"
    mesh = np.stack(
        [f.checked(seg / data.GRID / (c + ".tif"), h) for c, h in zip("xyz", f.MESH_HASH)], -1
    )
    args.output.mkdir(parents=True, exist_ok=False)
    xy = f.section(mesh, f.ZS[52], COLS)[:, :2]
    np.savetxt(
        args.output / "one.csv", np.column_stack([xy, np.full(len(xy), f.ZS[52])]), delimiter=","
    )
    for name, grid, info in geometry(scan, xy):
        folio.export(args.output / (name + ".tifxyz"), grid, "20250821151803", info)
    if args.weights:
        from .ink_argus import reader

        net = reader(args.weights, threads=1)
        images = {
            k: f.checked(seg / "ink-detection" / (f.PREFIX + suffix + ".tif"), h)
            for k, (suffix, h) in f.SCORES.items()
        }
    for name in NAMES:
        dest = args.output / (name + ".tifxyz")
        grid = np.stack([tifffile.imread(dest / (c + ".tif")) for c in "xyz"], -1)
        info = json.loads((dest / "trace.json").read_bytes())
        result, ref, u, d = carry_211.evaluate(mesh, grid, info, COLS)
        if args.weights:
            result.update(carry_211.assess_ink(scan, grid, ref, u, d, images, net))
        print(json.dumps(dict(method=name, **result), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
