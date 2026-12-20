"""Visual check on the directly supported natural PHerc.9B patch."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from scroll_layers._patch import _extend
from scroll_layers.tifxyz import read_tifxyz
from .donor_gaps import versions
from .guide_panels import surface
from .overlap_panels import LevelTwo
from .overlap_trial import digest
from .panels import Blocks, COLORS, LOW, HIGH, font, overlay, xy_crop


def read(study):
    tag = "20250919064353"
    info = json.loads((study/"natural-results.json").read_bytes())
    report = info["scans"]["PHerc0009B"]["sources"][tag]
    root = study/"natural"/"PHerc0009B"
    p, before, _ = read_tifxyz(root/tag)
    q, after, _ = read_tifxyz(root/("review-"+tag)/"surface.tifxyz")
    if (versions() != info["sources"] or len(report["choices"]) != 1
            or digest(p) != report["original"] or digest(q) != report["proposed"]
            or not np.array_equal(q[before], p[before])):
        raise ValueError("Check geometry and proposal digests")
    mask = after & ~before
    if mask.sum() != 72 or not mask[71:77, 265:277].all():
        raise ValueError("Unexpected patch")
    sl = np.s_[68:80, 262:280]
    gap = mask[sl]
    tmp = p[sl].astype(float)
    tmp[gap] = 0.
    _extend(tmp, ~gap, gap)
    initial = p.copy()
    initial[sl][gap] = tmp[gap]
    return (p, initial, q), report["choices"][0]


def render(cache, study, fetch=False):
    grids, record = read(study)
    reader = Blocks(LevelTwo(cache, fetch), memory=False)
    window = (261, 67, 281, 81)
    width, height, pitch, pad = 360, 252, 374, 18
    start, strip, spacing = 105, 134, 174
    page = Image.new("RGB", (2*pad+2*pitch+width, 983), "#0e1923")
    draw = ImageDraw.Draw(page)

    def title(x, y, msg, size=14, color="#e2ecf2", bold=False):
        draw.text((x, y), msg, font=font(size, bold), fill=color)

    title(pad, 12, "PHerc. 9B    /    A gap in an original trace", 22, bold=True)
    title(pad, 46, f"Original trace 20250919064353    ·    Donor 20250919125754    ·    "
          f"Level 2 at 9.604 µm/voxel    ·    Grayscale {LOW}–{HIGH}    ·    72 proposed vertices")
    colors = [COLORS[0], COLORS[1], COLORS[3]]
    for col, grid in enumerate(grids):
        left = pad+pitch*col
        title(left, 76, ("Original with missing area", "Minimum bending estimate",
                         "Scroll Layers with donor")[col], 17, colors[col], True)
        tile = surface(grid.astype(float), reader, window, (width, height))
        pen = ImageDraw.Draw(tile)
        pen.rectangle((63, 63, 279, 171), outline=colors[col], width=1)
        pen.rectangle((7, height-28, 135, height-5), fill="#102130")
        pen.line((14, height-16, 66, height-16), fill="#ffffff", width=2)
        pen.text((73, height-25), "500 µm", fill="#ffffff", font=font(12))
        page.paste(tile, (left, start))
    for j, (row, col) in enumerate(((71, 270), (74, 270), tuple(record["peak_rc"]))):
        reader.blocks.clear()
        pos = grids[-1][row, col]
        raw, origin, z = xy_crop(reader, pos, width, strip)
        top = start+height+spacing*j+12
        desc = ("Upper rim", "Center", "Largest correction")[j]
        title(pad, top, f"{desc}    ·    row {row}, column {col}    ·    XY at Z {z}    ·    "
              f"top left X {origin[0]}, Y {origin[1]}", 14, bold=True)
        for k, grid in enumerate(grids):
            page.paste(overlay(raw, origin, z, grid.astype(float), colors[k]),
                       (pad+pitch*k, top+24))
    title(pad, 904, "All three columns sample the same CT. There is no reference inside the gap. "
          "Check the neighboring slices before accepting a proposal.")
    title(pad, 937, "Vesuvius Challenge open data    ·    CC BY-NC 4.0    ·    "
          "Original meshes from vc-inpaint-trust by daskaersan    ·    DATA_SOURCES.md", 13)
    return page


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    page = render(args.cache, args.study, args.fetch)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    with args.out.open("xb") as file:
        page.save(file, format="PNG", optimize=True)
    print(page.size, args.out.stat().st_size)


if __name__ == "__main__":
    main()
