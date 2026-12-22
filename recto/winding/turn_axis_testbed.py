# SPDX-License-Identifier: MIT
"""Fixed PHerc. 211 two-mark cases and independent endpoint perturbations."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from recto.winding import (
    folio, folio_211 as f, folio_inputs as data, geodesic, carry, turn_211 as test,
    turn_pair, turn_pair_testbed as baseline,
)
from recto.winding import turn_axis as model


def extra_cases():
    # A held-out endpoint list on the same PHerc. 211 strip. It does not test a new sheet.
    rng = np.random.default_rng(86497031)
    for radius in (0, 4, 8):
        for i in range(12):
            # Neither endpoint coincides with any development endpoint column.
            cols = rng.choice(np.setdiff1d(np.arange(1, 120), [40, 80]), size=2, replace=False)
            rows = tuple(rng.integers(1, 104, size=2))
            angles = rng.random(2) * 2 * np.pi
            delta = radius * np.column_stack([np.cos(angles), np.sin(angles)])
            yield f"reserved_{radius}_{i}", rows, (cols[0], -1 - cols[1]), delta


def evaluate(w, ref, velocity, charts, case, fit=model.fit):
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
        g, info = fit(w, velocity, charts, marks)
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
            **{k: info[k] for k in ("center", "score", "offset", "spacing_error") if k in info},
        )
    except ValueError as exc:
        return dict(**out, failure=str(exc))


def main():
    from recto.winding.ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--case", help="Run only one named case")
    p.add_argument("--extra", action="store_true", help="Use the reserved endpoint list")
    p.add_argument("--baseline", action="store_true", help="Run Turn Pair")
    args = p.parse_args()
    cv2.setNumThreads(1)
    data.prepare(args.folder)
    seg = args.folder / "segment"
    mesh = np.stack(
        [f.checked(seg / data.GRID / (c + ".tif"), h) for c, h in zip("xyz", f.MESH_HASH)], -1
    )
    ref = np.stack([f.section(mesh, z, f.COLS) for z in f.ZS])
    scan = source(args.folder / "local.zarr")
    origin = np.asarray(f.BOX).reshape(2, 2).mean(0)
    w = folio.Window(scan, origin[None, None], f.ZS, f.BOX)
    velocity = carry.motion(w)
    charts = geodesic.field(w, velocity, 52)
    fit = turn_pair.fit if args.baseline else model.fit
    for case in extra_cases() if args.extra else baseline.cases():
        if not args.case or case[0] == args.case:
            print(json.dumps(evaluate(w, ref, velocity, charts, case, fit), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
