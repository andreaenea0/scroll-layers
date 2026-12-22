"""Turn network evidence into VC3D surfaces: python -m recto.axisfree OUT TILE.npz [TILE.npz ...]"""

import argparse
import json
import time
from pathlib import Path

import numpy as np

from .constraints import lines, split, steps, write_doubtful, write_relative, write_same
from .field import Field
from .flatten import flatten
from .order import windings
from .rays import pairs, paths
from .run import run, run_with_trust
from .solve import next_sheets
from .tifxyz import area, write
from .weigh import confirmed


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree", description=__doc__)
    a.add_argument("out", type=Path, help="new folder for the surfaces")
    a.add_argument("tiles", nargs="+", help=".npz tiles with origin_zyx, crest and s_recto")
    a.add_argument("--microns", type=float, required=True, help="voxel size of the tiles, not of level zero")
    a.add_argument("--level", type=float, default=0.4, help="crest probability kept as sheet (default 0.4)")
    a.add_argument("--step", type=float, default=20.0, help="grid pitch in voxels (default 20)")
    a.add_argument("--smallest", type=float, default=0.01, help="skip sheets below this area in cm2 (default 0.01)")
    a.add_argument("--trusted", type=float, default=0.95, help="least trust of a relative winding (default 0.95)")
    a.add_argument(
        "--sure",
        action="store_true",
        help="also write chains and lines without the places where a sheet may jump to its neighbour",
    )
    a.add_argument(
        "--weigh",
        action="store_true",
        help="leave out steps with more papyrus between their ends than one winding has; every tile needs ct4",
    )
    a.add_argument(
        "--long",
        action="store_true",
        help="also write counts over 3 to 15 windings, for `python -m recto.axisfree.rays`",
    )
    a.add_argument(
        "--workers",
        type=int,
        default=1,
        help="slabs solved at once; each needs about 2 GB per 3 million voxels of a slice",
    )
    a = a.parse_args()
    if a.out.exists():
        raise SystemExit(f"{a.out} exists")
    start = time.time()
    field = Field(a.tiles)
    if a.weigh and (missing := field.without_ct()):
        raise SystemExit(f"--weigh needs ct4 in every tile: {len(missing)} of {len(field.tiles)} have none")
    if a.sure:
        sheets, piece, _ = run_with_trust(field, a.level, a.workers)
    else:
        sheets = run(field, a.level, a.workers)
    print(f"{len(sheets.label)} patches in {sheets.label.max() + 1} sheets, {time.time() - start:.0f} s", flush=True)

    unit = (a.microns * 1e-4) ** 2
    size = np.bincount(sheets.label, sheets.patches.size) * unit
    wanted, light = size >= a.smallest, field.in_air(sheets)
    if light:
        dark, air = light
        print(f"{(wanted & dark).sum()} sheets in air left out (CT below {air})")
        wanted &= ~dark
    elif missing := field.without_ct():
        print(f"{len(missing)} of {len(field.tiles)} tiles have no ct4, so sheets in air are kept")
    a.out.mkdir(parents=True)
    rows, along, sure = [], [], []
    for k in np.flatnonzero(wanted):
        flat = flatten(sheets, k, a.step)
        if flat is None:
            continue
        grid, quality, facts = flat
        grid[(grid <= 0).any(-1)] = np.nan  # TIFXYZ marks missing vertices with coordinates below zero
        facts = {"area_cm2": area(grid) * unit, "voxel_size_um": a.microns / field.scale, **facts}
        if not facts["area_cm2"]:
            continue
        name = f"sheet_{k:05d}"
        if a.sure:
            member = sheets[k][0]
            own = sheets.patches.point[member], piece[member]
            sure += [(name, field.level_zero(part)) for line in lines(grid, a.step) for part in split(line, *own)]
        grid = field.level_zero(grid)  # VC3D and the spiral fit count voxels of the full scan
        write(a.out / f"{name}.tifxyz", grid, quality, a.step * field.scale, source="scroll-layers axisfree", **facts)
        rows.append({"name": name, **facts})
        along += [(name, line) for line in lines(grid, a.step)]
    rows.sort(key=lambda r: -r["area_cm2"])
    exported, facing = {r["name"] for r in rows}, next_sheets(sheets)
    winding, share = windings(sheets)
    for r in rows:
        k = int(r["name"][6:])
        own = -winding[sheets[k][0]]  # rises outward, like wind_a
        r["windings"], r["winding_share"] = [int(own.min()), int(own.max())], round(float(share[k]), 2)
        for side, word in ((1, "in_front"), (0, "behind")):
            found = [(f"sheet_{j:05d}", x) for j, x in facing.get((k, side), [])]
            r[word] = [f for f in found if f[0] in exported]
    total = sum(r["area_cm2"] for r in rows)
    result = {"tiles": [Path(t).name for t in a.tiles], "level": a.level, "area_cm2": total, "sheets": rows}
    (a.out / "sheets.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    outward, trust = steps(sheets, winding, field)
    if a.weigh:
        trust, heavy, weighed = confirmed(sheets.patches.point, outward, trust, field, min(a.trusted, 0.95))
        print(f"{heavy} of {weighed} trusted steps left out: too much papyrus for one winding")
    known = outward, trust
    chains, points = write_relative(a.out / "relative_windings.json", sheets, winding, field, a.trusted, known=known)
    print(f"{chains} chains of relative windings, {points} points")
    print("{} lines along the sheets, {} points".format(*write_same(a.out / "same_winding.json", along)))
    if a.sure:
        path = a.out / "relative_windings_sure.json"
        found = write_relative(path, sheets, winding, field, a.trusted, piece=piece, known=known)
        print("{} sure chains, {} points".format(*found))
        print("{} sure lines, {} points".format(*write_same(a.out / "same_winding_sure.json", sure)))
    if a.long:
        point, normal = sheets.patches.point, sheets.patches.normal
        found = paths(point, normal, sheets.label, sheets.turn, outward, trust)
        first, last, apart = pairs(*found).T
        ends = {"start": field.level_zero(point[first]), "end": field.level_zero(point[last])}
        np.savez_compressed(a.out / "long_counts.npz", windings=apart, **ends)
        print(f"{len(apart)} counts over 3 to 15 windings")
    unsure, _ = write_doubtful(a.out / "check_by_eye.json", sheets, winding, field, a.trusted, known=known)
    print(f"{unsure} steps to check by eye")
    print(f"{len(rows)} surfaces, {total:.1f} cm2, {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
