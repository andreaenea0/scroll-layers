"""Plot fixed cases with the original traces, both controls and the combined update."""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from .guide_panels import surface
from .overlap_trial import errors
from .paired_inputs import hole, inputs
from .paired_trial import METHODS, UM, NativeScan, load_blind, read, version, volume
from .paired_verify import published
from .panels import Blocks, COLORS, LOW, HIGH, font, overlay, xy_crop


def selection(records, sites):
    keys = sorted(records)
    scans = sorted({v["scan"] for v in sites.values()})
    early = [next(k for k in keys if sites[k]["scan"] == s) for s in scans]

    def change(k):
        row = records[k]["metrics"]
        return row["combined"]["mean"]-row["native"]["mean"]

    return early, [min(keys, key=change), max(keys, key=change)]


def render(cache, ct, study, fetch, extremes):
    expected, report = published()
    sites, blank = load_blind(study)
    records = report["records"]
    selected = selection(records, sites)[int(extremes)]
    meshes, _ = inputs(cache)
    pad, width, height, pitch = 20, 286, 114, 302
    start, stride = 110, 482
    page = Image.new("RGB", (2*pad+3*pitch+width, start+len(selected)*stride+62), "#0e1923")
    draw = ImageDraw.Draw(page)

    def label(x, y, msg, size=14, color="#e2ecf2", bold=False):
        draw.text((x, y), msg, font=font(size, bold), fill=color)

    group = "Largest gain and loss vs Inpaint" if extremes else "First gap on each scan"
    label(pad, 12, "One gap, three estimates    /    "+group, 21, bold=True)
    label(pad, 46, f"CT display {LOW}–{HIGH}    ·    Circles enclose the masked positions. "
          "Each XY cut passes through the reference center.    ·    9.362 µm/voxel", 14)
    captions = ("Reference trace", "VC3D Inpaint", "Biharmonic", "Scroll Layers correction")
    for j, caption in enumerate(captions):
        label(pad+pitch*j, 77, caption, 16, COLORS[j], True)

    for i, key in enumerate(selected):
        site = sites[key]
        sl, missing = hole(site)
        p = blank[site["source"]][sl]
        ref = meshes[site["source"]][sl].astype(float)
        path = study/"predictions"/(key+".npz")
        info, grids = read(path, key, version(), ~missing, p)
        if expected[key] != [info["results"][m] for m in METHODS]:
            raise ValueError(f"Different prediction for figure {key}")
        kind = "second trace" if info["donor"]["status"] == "refined" else (
            "CT" if info["ct"]["status"] == "refined" else "Inpaint retained")
        reader = Blocks(NativeScan(volume(site["scan"]), ct, fetch=fetch), memory=False)
        r, c = np.array(missing.shape)//2
        extent = site["radius"]+2
        rect = (c-extent, r-extent, c+extent, r+extent)
        raw, origin, z = xy_crop(reader, ref[r, c], width, height)
        top = start+stride*i
        label(pad, top, f"{key}    ·    radius {site['radius']}    ·    {missing.sum()} points"
              f"    ·    selection {kind}", 15, bold=True)
        for j, name in enumerate(("reference", "native", "biharmonic", "combined")):
            left = pad+pitch*j
            grid = grids[name].astype(float) if j else ref
            if j:
                a = errors(ref, grid, missing)
                if abs(a.mean()-records[key]["metrics"][name]["mean"]) > 1.e-7:
                    raise ValueError("Check error in figure")
                caption = f"MAE {a.mean():.3f} vx    /    {(a > 4).sum()} above 4"
            else:
                caption = f"Z {z}    ·    X {origin[0]}    ·    Y {origin[1]}"
            label(left, top+24, caption, 14, COLORS[j])
            tile = surface(grid, reader, rect, (width, width))
            pen = ImageDraw.Draw(tile)
            margin = round(width/extent)
            pen.ellipse((margin, margin, width-1-margin, width-1-margin), outline=COLORS[j])
            bar = round(500/UM/20*width/(2*extent))
            pen.rectangle((7, width-28, bar+75, width-5), fill="#102130")
            pen.line((14, width-16, 14+bar, width-16), fill="#ffffff", width=2)
            pen.text((bar+19, width-25), "500 µm", fill="#ffffff", font=font(12))
            page.paste(tile, (left, top+50))
            page.paste(overlay(raw, origin, z, grid, COLORS[j]), (left, top+width+60))
    y = start+len(selected)*stride-6
    label(pad, y, "MAE is absolute normal error averaged over the disc. XY labels give the "
          "top-left origin. Scale bars use nominal mesh pitch.")
    label(pad, y+28, "Vesuvius Challenge open data    ·    CC BY-NC 4.0    ·    "
          "Trace pairs identified via the ghostkit audit by EconLearn    ·    DATA_SOURCES.md", 13)
    return page


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--ct-cache", type=Path, required=True)
    parser.add_argument("--extremes", action="store_true")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    page = render(args.cache, args.ct_cache, args.study, args.fetch, args.extremes)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    with args.out.open("xb") as file:
        page.save(file, format="PNG", optimize=True)
    print(page.size, args.out.stat().st_size)


if __name__ == "__main__":
    main()
