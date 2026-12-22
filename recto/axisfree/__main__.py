"""Turn network evidence into VC3D surfaces: python -m recto.axisfree OUT TILE.npz [TILE.npz ...]"""

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .field import Field
from .flatten import flatten
from .graph import patches
from .native import library
from .solve import join, next_sheets, solve_slab
from .tifxyz import area, write

SLAB, MARGIN = 192, 16


def one_slab(job):
    field, z0, z1, level = job
    volumes = field.read(z0 - MARGIN, z1 + MARGIN)
    if volumes is None:
        return None
    crest, recto, origin = volumes
    np.greater_equal(crest, level * 255, out=crest, casting="unsafe")
    p, pairs = patches(crest, recto, origin, MARGIN)
    del volumes, crest, recto  # a full cross-section of a scroll fills the memory of a laptop
    return solve_slab(p, pairs) if len(p) else None


def run(field, level=0.4, workers=1):
    """Sheets over all tiles. Slabs of 192 slices are solved one by one, then joined."""
    library()
    starts = range(field.low[0], field.high[0], SLAB)
    jobs = [(field, z, min(z + SLAB, field.high[0]), level) for z in starts]
    if workers > 1:
        with ProcessPoolExecutor(workers, max_tasks_per_child=1) as pool:
            slabs = list(pool.map(one_slab, jobs))
    else:
        slabs = [one_slab(j) for j in jobs]
    slabs = [s for s in slabs if s is not None]
    if not slabs:
        raise SystemExit("No sheet in the field at this level")
    return join(slabs)


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree", description=__doc__)
    a.add_argument("out", type=Path, help="new folder for the surfaces")
    a.add_argument("tiles", nargs="+", help=".npz tiles with origin_zyx, crest and s_recto")
    a.add_argument("--microns", type=float, required=True, help="voxel size of the scan")
    a.add_argument("--level", type=float, default=0.4, help="crest probability kept as sheet (default 0.4)")
    a.add_argument("--step", type=float, default=20.0, help="grid pitch in voxels (default 20)")
    a.add_argument("--smallest", type=float, default=0.01, help="skip sheets below this area in cm2 (default 0.01)")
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
        mean = np.bincount(sheets.label, sheets.patches.size * value) / np.bincount(sheets.label, sheets.patches.size)
        print(f"{(wanted & (mean <= air)).sum()} sheets in air left out (CT below {air})")
        wanted &= mean > air
    rows = []
    for k in np.flatnonzero(wanted):
        flat = flatten(sheets, k, a.step)
        if flat is None:
            continue
        grid, quality, facts = flat
        facts = {"area_cm2": area(grid) * unit, "voxel_size_um": a.microns, **facts}
        if not facts["area_cm2"]:
            continue
        name = f"sheet_{k:05d}"
        write(a.out / f"{name}.tifxyz", grid, quality, a.step, source="scroll-layers axisfree", **facts)
        rows.append({"name": name, **facts})
    exported, facing = {r["name"] for r in rows}, next_sheets(sheets)
    for r in rows:
        for side, word in ((1, "in_front"), (0, "behind")):
            found = [(f"sheet_{j:05d}", x) for j, x in facing.get((int(r["name"][6:]), side), [])]
            r[word] = [f for f in found if f[0] in exported]
    total = sum(r["area_cm2"] for r in rows)
    result = {"tiles": [Path(t).name for t in a.tiles], "level": a.level, "area_cm2": total, "sheets": rows}
    (a.out / "sheets.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(f"{len(rows)} surfaces, {total:.1f} cm2, largest {rows[0]['area_cm2']:.2f} cm2, {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
