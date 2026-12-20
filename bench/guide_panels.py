"""Sample native CT in three competing coordinate systems and identical XY planes."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from scroll_layers._geometry import quadrilaterals
from scroll_layers.span import Guides
from scroll_layers.volume import PublicScan
from .panels import Blocks, font, grey, overlay, xy_crop, LOW, HIGH
from .span_score import evaluate, read_prediction


WIDTH = 472
DETAIL = 328
HEIGHT = 165
INK, MUTED = "#f3f5f6", "#bed0da"
COLORS = ("#8ad6ec", "#ffc867", "#66ecc1")


def surface(grid, reader, rect, size):
    """Sample bilinearly at pixel centers. No extrapolation across missing cells."""
    x0, y0, x1, y1 = rect
    width, height = size
    valid = quadrilaterals((grid >= 0).all(axis=2))
    out = np.empty((height, width), dtype=np.uint8)
    for start in range(0, width, 80):
        stop = min(width, start+80)
        y, x = np.mgrid[:height, start:stop]
        q = (y+x) % 12
        data = np.where(q < 2, 39, 23).astype(np.uint8)
        row = y0+(y+.5)*(y1-y0)/height
        col = x0+(x+.5)*(x1-x0)/width
        r = row.astype(int)
        c = col.astype(int)
        keep = valid[r, c]
        v = (row[keep]-r[keep])[:, None]
        u = (col[keep]-c[keep])[:, None]
        r, c = r[keep], c[keep]
        pt = ((1-v)*((1-u)*grid[r, c]+u*grid[r, c+1])
              + v*((1-u)*grid[r+1, c]+u*grid[r+1, c+1]))
        if len(pt):
            reader.blocks.clear()
            data[keep] = grey(reader.sample(pt))
        out[:, start:stop] = data
    return Image.fromarray(out).convert("RGB")


def paint(name, reference, guides, url, voxel_um, arrays, scan):
    """Always use the center of the crop and two fixed positions in it."""
    scores = evaluate(reference, guides, arrays, voxel_um)
    grids = [reference, arrays["spline"], arrays["solution"]]
    results = [None, scores["methods"]["spline"], scores["methods"]["solution"]]
    labels = ["Published TIFXYZ", "Cubic interpolation", "Scroll Layers"]
    reader = Blocks(scan, memory=False)
    h, w = np.subtract(reference.shape[:2], 1)
    if min(h, w) < 24:
        raise ValueError("Panel requires at least 24 by 24 cells")
    overview_height = int(round(WIDTH*h/w))
    x0, y0 = (w-WIDTH/20.)/2., (h-DETAIL/20.)/2.
    box = (x0, y0, w-x0, h-y0)
    # The integer positions are always taken on the reference, not the prediction.
    center = (int(h//2), int(w//2))
    p = [(center[0]-5, center[1]-6), (center[0]+5, center[1]+6)]
    pad, gutter = 27, 16
    pitch = WIDTH+gutter
    top = 168
    detail_y = top+overview_height+49
    start_y = detail_y+DETAIL+48
    bottom = start_y+2*HEIGHT+53
    page = Image.new("RGB", (2*pad+3*pitch-gutter, bottom+72), "#101922")
    pen = ImageDraw.Draw(page)

    def label(x, y, msg, size=16, color=INK, bold=False):
        pen.text((x, y), msg, fill=color, font=font(size, bold))

    accession = url.split("/volumes/")[0].split("/")[-1]
    label(pad, 16, f"{accession}   /   {name}      ·      {scores['target_area_cm2']:.2f} cm² of reference surface",
          25, INK, True)
    label(pad, 57, f"{scores['anchors']:,} landmarks across {len(guides.rows)} curves     ·     "
          f"{scores['target_vertices']:,} grid points     ·     {voxel_um:g} µm per voxel     ·     "
          f"Native CT window {LOW}–{HIGH}     ·     Hatching marks gaps", 16, MUTED)
    label(pad, detail_y-33, "Detail of the outlined region     /     One pixel per nominal voxel", 16, MUTED)
    for idx, (grid, title, score, color) in enumerate(zip(grids, labels, results, COLORS)):
        x = pad+idx*pitch
        label(x, 97, title, 21, color, True)
        if score:
            desc = (f"{score['coverage']:.1%} covered    ·    "
                    f"{score['distant']:,} / {score['faces']:,} faces ≥8 voxels away")
        else:
            desc = f"{scores['target_faces']:,} cells    ·    {w} × {h} cells at pitch 20"
        label(x, 133, desc, 15, MUTED)
        view = surface(grid, reader, (0, 0, w, h), (WIDTH, overview_height))
        page.paste(view, (x, top))
        pen.rectangle((x+WIDTH*x0/w, top+overview_height*y0/h,
                       x+WIDTH*(w-x0)/w, top+overview_height*(h-y0)/h), outline=color, width=2)
        page.paste(surface(grid, reader, box, (WIDTH, DETAIL)), (x, detail_y))
        # One physical millimeter at the nominal pitch, shown on the central detail.
        end = x+14+round(1000./voxel_um)
        y = detail_y+DETAIL-16
        pen.rectangle((x+7, y-18, end+65, y+7), fill="#101922")
        pen.line((x+14, y-4, end, y-4), fill=INK, width=3)
        label(end+7, y-13, "1 mm", 13, INK)
    for i, index in enumerate(p):
        reader.blocks.clear()
        raw, origin, z = xy_crop(reader, reference[index], WIDTH, HEIGHT)
        y = start_y+i*(HEIGHT+48)
        label(pad, y-32, f"XY     /     Z {z}      ·      X {origin[0]}–{origin[0]+WIDTH-1}"
              f"      ·      Y {origin[1]}–{origin[1]+HEIGHT-1}      ·      Reference row {index[0]}, column {index[1]}",
              16, MUTED)
        for k, (grid, col) in enumerate(zip(grids, COLORS)):
            page.paste(overlay(raw, origin, z, grid, col), (pad+k*pitch, y))
    label(pad, bottom+4, "Surface intensities sampled at the mesh. XY lines trace triangle intersections."
          " Coverage uses the entire patch. Scale bars are nominal on the surface.", 14, MUTED)
    label(pad, bottom+29, "Vesuvius Challenge open data     ·     CC BY-NC 4.0     ·     "
          "Sources and acquisition credits in DATA_SOURCES.md", 14, MUTED)
    return page


def comparison(name, reference, guides, url, voxel_um, arrays, scan, view):
    """Render a compact, lossless comparison suitable for an inline report."""
    scores = evaluate(reference, guides, arrays, voxel_um)
    grids = [reference, arrays["spline"], arrays["solution"]]
    results = [None, scores["methods"]["spline"], scores["methods"]["solution"]]
    labels = ["Published TIFXYZ", "Cubic interpolation", "Scroll Layers"]
    reader = Blocks(scan, memory=False)
    h, w = np.subtract(reference.shape[:2], 1)
    width = 294 if view == "overview" else 350
    height = int(round(width*h/w)) if view == "overview" else 210
    if min(h, w) < 24:
        raise ValueError("Panel requires at least 24 by 24 cells")
    pad, gutter = 18, 12
    pitch = width+gutter
    x0, y0 = (w-width/20.)/2., (h-height/20.)/2.
    box = (0, 0, w, h) if view == "overview" else (x0, y0, w-x0, h-y0)
    top = 131
    bottom = top+height+(73 if view == "xy" else 0)
    page = Image.new("RGB", (pad*2+pitch*3-gutter, bottom+54), "#101922")
    pen = ImageDraw.Draw(page)

    def label(x, y, msg, size=14, color=INK, bold=False):
        pen.text((x, y), msg, fill=color, font=font(size, bold))

    accession = url.split("/volumes/")[0].split("/")[-1]
    title = {"overview": "Full region", "detail": "Central surface detail", "xy": "XY sections"}[view]
    label(pad, 12, f"{accession}   /   {title}     ·     {scores['target_area_cm2']:.2f} cm² reference", 21, INK, True)
    label(pad, 46, f"{scores['anchors']:,} landmarks across {len(guides.rows)} curves   ·   "
          f"{scores['target_vertices']:,} vertices   ·   {voxel_um:g} µm/voxel   ·   "
          f"CT window {LOW}–{HIGH}   ·   Hatching marks gaps", 14, MUTED)
    for i, (grid, title, rec, color) in enumerate(zip(grids, labels, results, COLORS)):
        x = pad+pitch*i
        label(x, 76, title, 18, color, True)
        line = (f"{rec['coverage']:.1%} covered    ·    {rec['distant']:,} distant faces" if rec
                else f"{w} × {h} cells at pitch 20")
        label(x, 105, line, 14, MUTED)
        if view == "xy":
            continue
        page.paste(surface(grid, reader, box, (width, height)), (x, top))
        if view == "detail":
            end = x+14+round(1000./voxel_um)
            y = bottom-12
            pen.rectangle((x+7, y-18, end+65, y+7), fill="#101922")
            pen.line((x+14, y-4, end, y-4), fill=INK, width=3)
            label(end+7, y-13, "1 mm", 13, INK)
        else:
            dx, dy = width*350/(40*w), height*210/(40*h)
            cx, cy = x+width/2., top+height/2.
            pen.rectangle((cx-dx, cy-dy, cx+dx, cy+dy), outline=color, width=1)
    if view == "xy":
        for i, sign in enumerate((-1, 1)):
            r, c = h//2+sign*5, w//2+sign*6
            reader.blocks.clear()
            raw, origin, z = xy_crop(reader, reference[r, c], width, height//2)
            y = top+29+i*(height//2+38)
            label(pad, y-25, f"Z {z}      ·      X {origin[0]}–{origin[0]+width-1}"
                  f"      ·      Y {origin[1]}–{origin[1]+height//2-1}      ·      Reference row {r}, column {c}",
                  14, MUTED)
            for k, (grid, col) in enumerate(zip(grids, COLORS)):
                page.paste(overlay(raw, origin, z, grid, col), (pad+k*pitch, y))
    about = {"overview": "Outline marks the central detail.", "detail": "Nominal scale on mesh.",
             "xy": "Lines show triangle intersections."}[view]
    label(pad, bottom+8, about+"   Coverage and distant counts (≥8 voxels) refer to the full region.", 13, MUTED)
    label(pad, bottom+29, f"Vesuvius Challenge open data    ·    CC BY-NC 4.0    ·    {name}    ·    Credits in DATA_SOURCES.md", 13, MUTED)
    return page


def inputs(arm, key, args):
    from regions.regions import ROOT
    if arm == "wide":
        from .wide_example import reference, reference_crop, extract_guides, CASES, VOLUME, VOXEL
        mesh = reference(args.cache, args.fetch)
        return reference_crop(mesh, key), extract_guides(mesh, *CASES[key]), VOLUME, VOXEL
    meshes = args.meshes or args.cache/"mesh"
    if arm == "first":
        from regions.audit import target
        from regions.regions import sha
        plan = json.loads((ROOT.parent/"evidence/span-plan.json").read_bytes())["selection"]
        files = [ROOT/x for x in ("sources.json", "first/selection.json", "first/guides.json")]
        for path, field in zip(files, ("sources_sha256", "selection_file_sha256", "guides_file_sha256")):
            if sha(path.read_bytes()) != plan[field]:
                raise ValueError("Changed case or acquisition")
        catalog, cases, docs = [json.loads(p.read_bytes()) for p in files]
        rec = cases["cases"][key]
        truth = target(rec, catalog, meshes, fetch=args.fetch).astype(float)
    else:
        if arm == "second":
            from regions.followup import frozen, source_grid
            spec, docs = frozen(ROOT/arm, json.loads((ROOT.parent/"evidence/auto-plan.json").read_bytes())["selection"])
        else:
            from regions.third import load, source_grid
            spec, docs = load(ROOT/arm)
        scroll = key.split("-")[0]
        rec = spec[scroll]["chosen"][key]
        source = rec["source"]
        mesh = source_grid(scroll, source, spec[scroll]["sources"][source], meshes, args.fetch)
        i, j, side = rec["row"], rec["column"], 1+rec["cells_per_side"]
        truth = mesh[i:i+side, j:j+side].astype(float)
        if hashlib.sha256(np.ascontiguousarray(truth, dtype="<f4")).hexdigest() != rec["grid_sha256"]:
            raise ValueError("Different CT crop")
    doc = docs[key]
    return truth, Guides(doc["rows"], doc["cols"], doc["xyz"]), doc["volume_url"], rec["voxel_um"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=("first", "second", "third", "wide"), required=True)
    parser.add_argument("--case", required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--meshes", type=Path)
    parser.add_argument("--run", type=Path, required=True, help="directory containing predicted case subfolders")
    parser.add_argument("--out", type=Path, required=True, help="new PNG file or new directory for --split")
    parser.add_argument("--split", action="store_true", help="separate compact figures for a report")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    grid, guides, url, um = inputs(args.study, args.case, args)
    arrays, info = read_prediction(args.run/args.case, guides, url)
    if info["fit"] != "register":
        raise ValueError("Panels require the register fit")
    scan = PublicScan(url, args.cache, fetch=args.fetch)
    if args.split:
        args.out.mkdir(exist_ok=False, parents=True)
        for view in ("overview", "detail", "xy"):
            fig = comparison(args.case, grid, guides, url, um, arrays, scan, view)
            with (args.out/(view+".png")).open("xb") as file:
                fig.save(file, "PNG", optimize=True)
        return
    image = paint(args.case, grid, guides, url, um, arrays, scan)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    with args.out.open("xb") as f:
        image.save(f, "PNG")


if __name__ == "__main__":
    main()
