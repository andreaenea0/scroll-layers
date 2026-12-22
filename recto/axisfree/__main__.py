"""Turn network evidence into VC3D surfaces: python -m recto.axisfree OUT TILE.npz [TILE.npz ...]"""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from .constraints import lines, write_doubtful, write_relative, write_same
from .field import Field
from .flatten import flatten
from .order import windings
from .run import run
from .solve import next_sheets
from .tifxyz import area, write


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree", description=__doc__)
    a.add_argument("out", type=Path, help="new folder for the surfaces")
    a.add_argument("tiles", nargs="+", help=".npz tiles with origin_zyx, crest and s_recto")
    a.add_argument("--microns", type=float, required=True, help="voxel size of the tiles, not of level zero")
    a.add_argument("--level", type=float, default=0.4, help="crest probability kept as sheet (default 0.4)")
    a.add_argument("--step", type=float, default=20.0, help="grid pitch in voxels (default 20)")
    a.add_argument("--smallest", type=float, default=0.01, help="skip sheets below this area in cm2 (default 0.01)")
    a.add_argument("--trusted", type=float, default=0.95, help="least trust of a relative winding (default 0.95)")
    a.add_argument("--workers", type=int, default=1, help="slabs solved at once; each needs about 2 GB")
    a = a.parse_args()
    if a.out.exists():
        raise SystemExit(f"{a.out} exists")
    start = time.time()
    field = Field(a.tiles)
    sheets = run(field, a.level, a.workers)
    print(f"{len(sheets.label)} patches in {sheets.label.max() + 1} sheets, {time.time() - start:.0f} s", flush=True)

    unit = (a.microns * 1e-4) ** 2
    size = np.bincount(sheets.label, sheets.patches.size) * unit
    wanted, light = size >= a.smallest, field.brightness(sheets.patches.point)
    if light:
        value, air = light
        known = np.isfinite(value)  # a patch at the corner of a missing tile can lie outside every tile
        label, weight = sheets.label[known], sheets.patches.size[known]
        total, count = np.bincount(label, weight * value[known], len(size)), np.bincount(label, weight, len(size))
        dark = (count > 0) & (total <= air * count)
        print(f"{(wanted & dark).sum()} sheets in air left out (CT below {air})")
        wanted &= ~dark
    a.out.mkdir(parents=True)
    rows, along = [], []
    for k in np.flatnonzero(wanted):
        flat = flatten(sheets, k, a.step)
        if flat is None:
            continue
        grid, quality, facts = flat
        grid[(grid <= 0).any(-1)] = np.nan  # TIFXYZ marks missing vertices with coordinates below zero
        facts = {"area_cm2": area(grid) * unit, "voxel_size_um": a.microns / field.scale, **facts}
        if not facts["area_cm2"]:
            continue
        name, grid = f"sheet_{k:05d}", field.level_zero(grid)  # VC3D and the spiral fit count voxels of the full scan
        write(a.out / f"{name}.tifxyz", grid, quality, a.step * field.scale, source="scroll-layers axisfree", **facts)
        rows.append({"name": name, **facts})
        along += [(name, line) for line in lines(grid, a.step)]
    rows.sort(key=lambda r: -r["area_cm2"])
    exported, facing = {r["name"] for r in rows}, next_sheets(sheets)
    winding, share = windings(sheets)
    for r in rows:
        k = int(r["name"][6:])
        own = winding[sheets[k][0]]
        r["windings"], r["winding_share"] = [int(own.min()), int(own.max())], round(float(share[k]), 2)
        for side, word in ((1, "in_front"), (0, "behind")):
            found = [(f"sheet_{j:05d}", x) for j, x in facing.get((k, side), [])]
            r[word] = [f for f in found if f[0] in exported]
    total = sum(r["area_cm2"] for r in rows)
    result = {"tiles": [Path(t).name for t in a.tiles], "level": a.level, "area_cm2": total, "sheets": rows}
    (a.out / "sheets.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    chains, points = write_relative(a.out / "relative_windings.json", sheets, winding, field, a.trusted)
    print(f"{chains} chains of relative windings, {points} points")
    print("{} lines along the sheets, {} points".format(*write_same(a.out / "same_winding.json", along)))
    print(
        "{} steps to check by eye".format(
            write_doubtful(a.out / "check_by_eye.json", sheets, winding, field, a.trusted)[0]
        )
    )
    print(f"{len(rows)} surfaces, {total:.1f} cm2, {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
