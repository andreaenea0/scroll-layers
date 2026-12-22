# SPDX-License-Identifier: MIT
"""Sensitivity of the PHerc. 211 two-mark trace to pitch, center and marked slice."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from . import carry, folio, folio_211 as f, folio_inputs as data, geodesic, turn, turn_211 as test


def sweep(scan, mesh):
    ref = np.stack([f.section(mesh, z, f.COLS) for z in f.ZS])
    w = folio.Window(scan, ref[52:53, [0, -1], :2], f.ZS, f.BOX)
    vel = carry.motion(w)
    for row in (52, 10, 31, 73, 94):
        xy = ref[row, [0, -1], :2]
        controls = [(0, 0, 20)]
        if row == 52:
            controls += [(0, 0, 18), (0, 0, 22), (24, 0, 20), (-24, 0, 20), (0, 24, 20), (0, -24, 20)]
        if not np.isfinite(xy).all():
            yield dict(z=int(f.ZS[row]), failure="Marked endpoint unavailable")
            continue
        charts = geodesic.field(w, vel, row)
        for dx, dy, pitch in controls:
            report = dict(z=int(f.ZS[row]), dx=dx, dy=dy, pitch=pitch)
            try:
                grid, info = turn.fit(
                    w, vel, charts, row, xy, test.CENTER + (dx, dy), test.RADII, pitch
                )
                _, _, d = test.compare(ref, grid, info)
                valid = np.isfinite(ref).all(-1)
                mask = valid & (abs(f.ZS - f.ZS[row])[:, None] >= 40)
                report.update(
                    summary=f.folio_transfer.summary(d, mask),
                    contacts=info["contact_pairs"],
                    warnings=info["order_warnings"],
                    opposing_triangles=info["opposing_triangles"],
                    opposing_neighbors=info["opposing_neighbors"],
                )
            except ValueError as e:
                report.update(failure=str(e))
            yield report


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    cv2.setNumThreads(1)
    data.prepare(args.folder)
    seg = args.folder / "segment"
    mesh = np.stack(
        [f.checked(seg / data.GRID / (c + ".tif"), h) for c, h in zip("xyz", f.MESH_HASH)], -1
    )
    for report in sweep(source(args.folder / "local.zarr"), mesh):
        print(json.dumps(report, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
