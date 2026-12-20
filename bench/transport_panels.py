"""Plot measured CT on the selected meshes plus intersections at two fixed XY planes."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from regions.fourth import SCANS
from regions.spatial import select
from regions.transport import measure, read
from scroll_layers.scan import NativeScan
from .guide_panels import INK, MUTED, COLORS, surface
from .panels import LOW, HIGH, Blocks, font, overlay, xy_crop


def comparison(case, reference, data, record, scan, um):
    """Use a fixed center crop and two positions in the reference coordinate frame."""
    width, detail, section = 348, 182, 128
    pad, gutter = 18, 12
    pitch = width+gutter
    top = 136
    close = top+width+43
    first = close+detail+42
    second = first+section+39
    bottom = second+section
    page = Image.new("RGB", (2*pad+3*pitch-gutter, bottom+67), "#101922")
    pen = ImageDraw.Draw(page)

    def label(x, y, msg, size=14, color=INK, bold=False):
        pen.text((x, y), msg, fill=color, font=font(size, bold))

    reader = Blocks(scan, memory=False)
    score = record["methods"]
    target = score["spline"]
    shape = np.subtract(reference.shape[:2], 1)
    if tuple(shape) != (72, 72) or data["pin"].sum() != 49:
        raise ValueError("This view is for the 49-mark spatial study")
    grids = [reference, data["prior"], np.where(data["compact"][..., None], data["xyz"], -1.)]
    title = ("Reference mesh", "Cubic interpolation", "Transport · compact screen")
    names = (None, "spline", "compact")
    dx, dy = width/40, detail/40
    box = (36-dx, 36-dy, 36+dx, 36+dy)
    label(pad, 12, f"{case}     /     49 landmarks     ·     {target['target_area_cm2']:.3f} cm² of reference",
          21, INK, True)
    label(pad, 48, f"{um:g} µm/voxel     ·     5,329 vertices     ·     Native CT window {LOW}–{HIGH}"
          "     ·     Hatching marks withheld regions", 14, MUTED)
    label(pad, close-28, "Central rectangle at one pixel per nominal voxel", 14, MUTED)
    for i, (grid, header, name, color) in enumerate(zip(grids, title, names, COLORS)):
        x = pad+i*pitch
        label(x, 78, header, 17, color, True)
        line = "72 × 72 cells at pitch 20"
        if name:
            result = score[name]
            resolution = result["hits"]/result["target_faces"]
            line = (f"{resolution:.1%} covered    ·    "
                    f"{result['distant']:,} / {result['faces']:,} distant")
        label(x, 106, line, 14, MUTED)
        page.paste(surface(grid, reader, (0, 0, 72, 72), (width, width)), (x, top))
        pen.rectangle(tuple((x, top, x, top)+np.array(box)*width/72), outline=color, width=1)
        page.paste(surface(grid, reader, box, (width, detail)), (x, close))
        y = close+detail-16
        end = x+14+round(250./um)
        pen.rectangle((x+7, y-14, end+65, y+7), fill="#101922")
        pen.line((x+14, y-4, end, y-4), fill=INK, width=3)
        label(end+7, y-13, "250 µm", 13)
    for r, c, y in ((31, 30, first), (41, 42, second)):
        reader.blocks.clear()
        raw, origin, z = xy_crop(reader, reference[r, c], width, section)
        label(pad, y-26, f"XY at Z {z}      ·      X {origin[0]}–{origin[0]+width-1}"
              f"      ·      Y {origin[1]}–{origin[1]+section-1}      ·      Reference row {r}, column {c}",
              14, MUTED)
        for k, (grid, col) in enumerate(zip(grids, COLORS)):
            page.paste(overlay(raw, origin, z, grid, col), (pad+k*pitch, y))
    label(pad, bottom+12, "Colors show mesh intersections. Bars use nominal surface scale. Distant faces are ≥8 native voxels away.",
          13, MUTED)
    label(pad, bottom+35, "Vesuvius Challenge open data     ·     CC BY-NC 4.0     ·     Acquisition credits in DATA_SOURCES.md",
          13, MUTED)
    return page


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory for new figures")
    parser.add_argument("--run", type=Path, required=True, help="completed spatial study")
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--meshes", type=Path, default=Path("cache/mesh"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--cases", nargs="+", help="default is the three B1 regions")
    args = parser.parse_args()
    scores = json.loads((args.run/"transport.json").read_bytes())["cases"]
    _, docs, refs = select(args.meshes, args.fetch)
    args.out.mkdir(exist_ok=True, parents=True)
    for case in args.cases or sorted(k for k in docs if k.endswith("-B1")):
        doc, ref = docs[case], refs[case]
        rec = measure(case, doc, ref, args.run)
        if rec != scores[case]:
            raise ValueError("Different numerical results")
        data, _ = read(case, doc, args.run)
        scan = NativeScan(doc["volume_url"], args.cache, fetch=args.fetch)
        page = comparison(case, ref, data, rec, scan, SCANS[case.split("-")[0]][1])
        path = args.out/(case+".png")
        with path.open("xb") as file:
            page.save(file, format="PNG", optimize=True)
        print(case, path.stat().st_size, flush=True)


if __name__ == "__main__":
    main()
