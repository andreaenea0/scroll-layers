"""Show the four fixed first gaps and both extremes of the strict CT refit."""
import argparse
import json
from pathlib import Path
import tarfile

import numpy as np
from PIL import Image, ImageDraw

from .guide_panels import surface
from .overlap_inputs import TRUST, grid, read_public
from .overlap_trial import errors
from .panels import Blocks, COLORS, LOW, HIGH, font, overlay, xy_crop
from .refit_trial import EXCLUDED, VOLUMES, read_cases, read_saved, revision, volume


def selection(records):
    keys = sorted(k for k, r in records.items() if r["segment"] != EXCLUDED)
    first = [(next(k for k in keys if records[k]["scan"] == scan), 1)
             for scan in sorted(VOLUMES)]
    holes = [(k, int(h)) for k in keys for h in records[k]["methods"]["strict"]["gaps"]]

    def change(pair):
        key, h = pair
        a, b = records[key]["methods"]["strict"]["gaps"][str(h)]["mae"]
        return b-a

    return first, [min(holes, key=change), max(holes, key=change)]


def render(cache, ct, study, fetch, extremes):
    report = json.loads((study/"results.json").read_bytes())
    version = revision()
    if report["sources"] != version:
        raise ValueError("Check numerical study version")
    records = report["records"]
    cases = read_cases(cache, False, False)
    picks = selection(records)[int(extremes)]
    width, height, pitch, pad = 326, 132, 340, 20
    start, stride = 118, 554
    page = Image.new("RGB", (2*pad+2*pitch+width, start+len(picks)*stride+65), "#0e1923")
    draw = ImageDraw.Draw(page)

    def label(x, y, msg, size=14, color="#e2ecf2", bold=False):
        draw.text((x, y), msg, font=font(size, bold), fill=color)

    group = "Largest gain and loss" if extremes else "First gap on each scan"
    label(pad, 12, "Inpaint with and without CT refitting    /    "+group, 21, bold=True)
    label(pad, 48, f"CT display {LOW}–{HIGH}    ·    Circles enclose the masked positions. "
          "Each XY cut passes through the reference center.", 14)
    colors = (COLORS[0], COLORS[1], COLORS[3])
    for i, caption in enumerate(("Reference trace", "Standard Inpaint", "Scroll Layers refit")):
        label(pad+pitch*i, 81, caption, 17, colors[i], True)

    with tarfile.open(fileobj=read_public(cache, TRUST, False), mode="r:gz") as data:
        for i, (key, h) in enumerate(picks):
            acc, sid, labels, _, fill, mesh_pitch, _ = cases[key]
            mask = labels == h
            ref = grid(data, "data/seg/"+acc+"/"+sid+"/unpunched.tifxyz").astype(float)
            path = study/(key.replace("/", "-")+".npz")
            saved, info = read_saved(path, key, cases[key], version)
            result = records[key]["methods"]["strict"]
            if result["digest"] != info["methods"]["strict"]["digest"]:
                raise ValueError("Figure and measurement disagree")
            candidate = saved["strict"]
            stats = result["gaps"][str(h)]
            scan, _, um = volume(acc, ct, fetch)
            reader = Blocks(scan, memory=False)
            y, x = np.where(mask)
            r, c = int((y.max()+y.min())//2), int((x.max()+x.min())//2)
            radius = int((y.max()-y.min())//2)
            extent = radius+2
            rect = (c-extent, r-extent, c+extent, r+extent)
            if min(rect[:2]) < 0 or rect[2] >= ref.shape[1] or rect[3] >= ref.shape[0]:
                raise ValueError("Insufficient source margin")
            yy, xx = np.indices(mask.shape)
            if not np.array_equal(mask, (yy-r)**2+(xx-c)**2 <= radius**2):
                raise ValueError("Unexpected public disc")
            top = start+stride*i
            raw, origin, z = xy_crop(reader, ref[r, c], width, height)
            label(pad, top, f"{key}    ·    gap {h}    ·    {mask.sum()} points    ·    "
                  f"{stats['moved']} moved    ·    {um:g} µm/voxel", 15, bold=True)
            for k, p in enumerate((ref, fill, candidate)):
                left = pad+pitch*k
                if k:
                    a = errors(ref, p, mask)
                    if abs(a.mean()-stats["mae"][k-1]) > 1.e-6:
                        raise ValueError("Check normal errors")
                    caption = f"MAE {a.mean():.3f} vx    /    {(a > 4).sum()} above 4"
                else:
                    caption = f"Z {z}    ·    X {origin[0]}    ·    Y {origin[1]}"
                label(left, top+24, caption, 14, colors[k])
                tile = surface(p.astype(float), reader, rect, (width, width))
                pen = ImageDraw.Draw(tile)
                m = round(width/extent)
                pen.ellipse((m, m, width-1-m, width-1-m), outline=colors[k], width=1)
                bar = round(500/um/mesh_pitch*width/(2*extent))
                pen.rectangle((7, width-28, bar+75, width-5), fill="#102130")
                pen.line((14, width-16, 14+bar, width-16), fill="#ffffff", width=2)
                pen.text((bar+19, width-25), "500 µm", fill="#ffffff", font=font(12))
                page.paste(tile, (left, top+50))
                page.paste(overlay(raw, origin, z, p.astype(float), colors[k]),
                           (left, top+width+60))
    y = start+len(picks)*stride-6
    label(pad, y, "MAE is absolute normal error averaged over the disc. XY labels give the "
          "top-left origin. Scale bars use nominal mesh pitch.")
    label(pad, y+28, "Vesuvius Challenge open data    ·    CC BY-NC 4.0    ·    "
          "Public geometry from vc-inpaint-trust by daskaersan    ·    DATA_SOURCES.md", 13)
    return page


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--ct-cache", type=Path)
    parser.add_argument("--extremes", action="store_true")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    page = render(args.cache, args.ct_cache or args.cache, args.study, args.fetch, args.extremes)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    with args.out.open("xb") as file:
        page.save(file, format="PNG", optimize=True)
    print(page.size, args.out.stat().st_size)


if __name__ == "__main__":
    main()
