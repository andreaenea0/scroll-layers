"""Plot measured CT and registered XY cuts for a fixed set of PHerc.9B gaps."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from scroll_layers.volume import PublicScan, _HOST, _metadata, _request, _write
from .guide_panels import surface
from .overlap_inputs import PITCH, evaluation_arrays
from .overlap_trial import digest, sources
from .panels import Blocks, COLORS, LOW, HIGH, font, overlay, xy_crop


VOLUME = "20250820154339-2.401um-0.3m-77keV-masked.zarr"


class LevelTwo(PublicScan):
    """Fixed level-two, uncompressed uint8 CT in the published comparison frame."""

    def __init__(self, cache, fetch=False):
        self.base = f"https://{_HOST}/PHerc0009B/volumes/{VOLUME}/2"
        self.path = Path(cache)/"volumes"/"PHerc0009B"/VOLUME/"2"
        self.fetch = fetch is True
        self.workers = 4
        metadata = self.path/".zarray"
        if not metadata.is_file() and self.fetch:
            data = _request(self.base+"/.zarray", 65536)
            _metadata(data)
            _write(metadata, data)
        self.shape = _metadata(metadata.read_bytes())
        if tuple(self.shape) != (7278, 7065, 7065):
            raise ValueError("Check PHerc.9B registration")


def cases(records):
    repeat = sorted(k for k in records if records[k]["group"] == "repeat")

    def change(key):
        methods = records[key]["methods"]
        return methods["ours"]["mean"]-methods["off"]["mean"]

    def crossings(key):
        return records[key]["methods"]["ours"]["new4"]

    return list(dict.fromkeys(["9B-01-r10", repeat[0], max(repeat, key=change),
                               max(repeat, key=crossings)]))


def render(cache, study, fetch=False):
    report = json.loads((study/"results.json").read_bytes())
    if report["sources"] != sources():
        raise ValueError("Use the solver matching the numerical study")
    records = report["records"]
    keys = cases(records)
    reader = Blocks(LevelTwo(cache, fetch), memory=False)
    width, height, pitch, pad = 264, 96, 278, 18
    start, stride = 108, width+height+95
    page = Image.new("RGB", (2*pad+3*pitch+width, start+len(keys)*stride+61), "#0e1923")
    draw = ImageDraw.Draw(page)

    def label(x, y, text, size=14, color="#e2ecf2", bold=False):
        draw.text((x, y), text, font=font(size, bold), fill=color)

    label(pad, 12, "PHerc. 9B    /    Repairing gaps with an overlapping trace", 22, bold=True)
    label(pad, 48, f"Level 2  ·  9.604 µm/voxel  ·  CT display {LOW}–{HIGH}  ·  Circles mark the removed discs."
          "   Each XY cut crosses the reference center.")
    for i, caption in enumerate(("Reference trace", "Standard Inpaint", "Damped transfer", "Scroll Layers")):
        label(pad+pitch*i, 78, caption, 17, COLORS[i], True)

    for row, key in enumerate(keys):
        rec = records[key]
        fields = evaluation_arrays(cache, rec["group"])
        target = fields[key+"_ref"].astype(float)
        mask = fields[key+"_mask"].astype(bool)
        candidate = np.load(study/"predictions"/(key+".npy"), allow_pickle=False)
        if digest(candidate) != rec["proposal"]:
            raise ValueError("Proposal digest mismatch")
        grids = (target, fields[key+"_off"], fields[key+"_transfer"], candidate)
        i, j = np.asarray(mask.shape)//2
        radius = int(np.max(np.where(mask)[0])-i)
        extent = radius+2
        box = (j-extent, i-extent, j+extent, i+extent)
        top = start+stride*row
        reader.blocks.clear()
        raw, origin, z = xy_crop(reader, target[i, j], width, height)
        label(pad, top, f"{key}    ·    {mask.sum()} positions    ·    Mean absolute normal error in voxels"
              "    /    number above 4", 15, bold=True)
        for k, (grid, name) in enumerate(zip(grids, (None, "off", "transfer", "ours"))):
            x = pad+pitch*k
            if name is None:
                line = f"Z {z}   ·   X {origin[0]}   ·   Y {origin[1]}"
            else:
                recm = rec["methods"][name]
                line = f"{recm['mean']:.3f} vx    /    {recm['over4']} above 4"
            label(x, top+24, line, 14, COLORS[k])
            tile = surface(grid.astype(float), reader, box, (width, width))
            pen = ImageDraw.Draw(tile)
            margin = width//extent
            pen.ellipse((margin, margin, width-1-margin, width-1-margin), outline=COLORS[k], width=1)
            bar = round(500/9.604/PITCH*width/(2*extent))
            pen.rectangle((7, width-28, bar+75, width-5), fill="#102130")
            pen.line((14, width-16, 14+bar, width-16), fill="#ffffff", width=2)
            pen.text((bar+19, width-25), "500 µm", fill="#ffffff", font=font(12))
            page.paste(tile, (x, top+48))
            page.paste(overlay(raw, origin, z, grid.astype(float), COLORS[k]), (x, top+width+56))
    y = start+len(keys)*stride-20
    label(pad, y, "XY labels give the top-left origin. Lines show mesh intersections. The two bottom examples include the smallest gain and new errors.")
    label(pad, y+26, "Vesuvius Challenge open data    ·    CC BY-NC 4.0    ·    Comparison inputs by daskaersan and Alex Thimonier    ·    DATA_SOURCES.md", 13)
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
