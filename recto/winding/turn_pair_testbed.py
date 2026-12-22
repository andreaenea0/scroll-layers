# SPDX-License-Identifier: MIT
"""Displace the two marks in XY and shorten the arc on the PHerc. 211 development strip."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from . import carry, folio, folio_211 as f, folio_inputs as data, geodesic, turn_pair, turn_211 as test


def cases():
    yield "nominal", (52, 52), (0, -1), np.zeros((2, 2))
    yield "bottom_to_top", (0, 104), (0, -1), np.zeros((2, 2))
    yield "top_to_bottom", (104, 0), (0, -1), np.zeros((2, 2))
    rng = np.random.default_rng(763916)
    for radius in (2, 4, 8):
        for i in range(12):
            theta = rng.random(2) * (2 * np.pi)
            delta = radius * np.column_stack([np.cos(theta), np.sin(theta)])
            yield f"offset_{radius}_{i}", (52, 52), (0, -1), delta
    for a in range(4):
        for b in range(4):
            if a + b > 0:
                yield f"short_{a}_{b}", (52, 52), (40 * a, -1 - 40 * b), np.zeros((2, 2))


def evaluate(w, ref, velocity, charts, case):
    name, rows, columns, delta = case
    rows = np.array(rows)
    marks = np.column_stack([ref[rows, columns, :2] + delta, f.ZS[rows]])
    r = ref[:, columns[0]:len(ref[0]) + columns[1] + 1]
    valid = np.isfinite(r).all(-1)
    dz = abs(f.ZS[:, None] - f.ZS[rows]).min(1)[:, None]
    away = valid & (dz >= 40)
    out = dict(case=name, n=int(away.sum()))
    if not np.isfinite(marks).all():
        return dict(**out, failure="Missing reference mark")
    try:
        g, info = turn_pair.fit(w, velocity, charts, marks)
        d = np.full(valid.shape, np.nan)
        for k, sel in enumerate(valid):
            d[k, sel] = test.correspondence(r[k, sel], g[k])[1]
        flags = {k: info[k] for k in ("contact_pairs", "order_warnings",
                                       "opposing_triangles", "opposing_neighbors")}
        return dict(
            **out, away=f.folio_transfer.summary(d, away), all=f.folio_transfer.summary(d, valid),
            side=info["side"], pitch=info["pitch"], strength=info["strength"],
            max_mark_error=info["max_mark_error"], area_voxels2=info["area_voxels2"],
            flags=flags, rejected=bool(any(flags.values())),
        )
    except ValueError as exc:
        return dict(**out, failure=str(exc))


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--case", help="Run only one named case")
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
    for case in cases():
        if not args.case or case[0] == args.case:
            print(json.dumps(evaluate(w, ref, velocity, charts, case), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
