# SPDX-License-Identifier: MIT
"""Fixed PHerc. 211 development sweep with independent endpoint heights."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from . import carry, folio, folio_211 as f, folio_inputs as data, geodesic, turn_mid, turn_211 as test

ROWS = (0, 10, 21, 31, 42, 52, 62, 73, 83, 94, 104)


def evaluate(w, ref, velocity, charts, i, j):
    rows = np.array([i, j])
    ends = ref[rows, [0, -1], :2]
    marks = np.column_stack((ends, f.ZS[rows]))
    valid = np.isfinite(ref).all(-1)
    dz = abs(f.ZS[:, None] - f.ZS[rows]).min(1)[:, None]
    away = valid & (dz >= 40)
    out = dict(z=f.ZS[rows].tolist(), n=int(away.sum()))
    if not np.isfinite(marks).all():
        return dict(**out, failure="Endpoint outside reference")
    try:
        g, info = turn_mid.fit(w, velocity, charts, marks, test.CENTER, test.RADII, 20)
        d = np.full(valid.shape, np.nan)
        for k, sel in enumerate(valid):
            d[k, sel] = test.correspondence(ref[k, sel], g[k])[1]
        return dict(
            **out, away=f.folio_transfer.summary(d, away), all=f.folio_transfer.summary(d, valid),
            mark_error=info["max_mark_error"], return_error=max(info["round_trip"]),
            contacts=info["contact_pairs"], warnings=info["order_warnings"],
            opposing_triangles=info["opposing_triangles"],
            opposing_neighbors=info["opposing_neighbors"],
        )
    except ValueError as e:
        return dict(**out, failure=str(e))


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--row", type=int, choices=ROWS, help="Restrict the first endpoint to one row")
    args = p.parse_args()
    cv2.setNumThreads(1)
    data.prepare(args.folder)
    seg = args.folder / "segment"
    mesh = np.stack(
        [f.checked(seg / data.GRID / (c + ".tif"), h) for c, h in zip("xyz", f.MESH_HASH)], -1
    )
    ref = np.stack([f.section(mesh, z, f.COLS) for z in f.ZS])
    scan = source(args.folder / "local.zarr")
    w = folio.Window(scan, ref[52:53, [0, -1], :2], f.ZS, f.BOX)
    velocity = carry.motion(w)
    charts = geodesic.field(w, velocity, 52)
    for i in ROWS if args.row is None else [args.row]:
        for j in ROWS:
            print(json.dumps(evaluate(w, ref, velocity, charts, i, j), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
