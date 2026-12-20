"""Inspect the largest simulated VC3D correction on PHerc0800 in actual CT."""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from regions.quality import Target
from scroll_layers.draft_cli import _read
from scroll_layers.scan import NativeScan
from scroll_layers.tifxyz import read_tifxyz
from .edit_example import NAME
from .guide_panels import inputs, surface
from .panels import Blocks, font, xy_crop, overlay, LOW, HIGH

PAPER = "#101922"
INK, MUTED = "#f3f5f6", "#bed0da"
COLORS = ("#ffc867", "#66ecc1", "#8ad6ec")
W, PAD, GAP = 400, 23, 16
WIDTH = PAD*2+3*W+GAP*2


def panel(args):
    trial = args.run
    data, before = _read(trial/"initial")
    _, after = _read(trial/"revised")
    if (after["previous"] != before["surface_uuid"] or before["fit"] != "lattice" or
            not after["changes"]):
        raise ValueError("Missing or unrelated review")
    log = json.loads((trial/"measures.json").read_bytes())
    truth, _, url, um = inputs("first", NAME, args)
    scan = NativeScan(url, args.cache, fetch=args.fetch)
    if (scan.base != before["volume"] or scan.base != after["volume"]
            or log["case"] != NAME or not log["simulated"]):
        raise ValueError("This example requires the original simulation")
    reader = Blocks(scan, memory=False)
    metric = Target(truth, json.loads((trial/"marks.json").read_bytes())["rows"], um)
    surfaces = []
    captions = []
    ref = None
    for folder in ("initial", "revised"):
        xyz, ok, _ = read_tifxyz(trial/folder/"surface.tifxyz")
        score, ref = metric.coverage(xyz, ok, ref)
        if any(score[k] != log["methods"][folder][k]
               for k in ("hits", "distant", "faces", "target_faces")):
            raise ValueError("Counts differ from the measured example")
        surfaces.append(np.where(ok[..., None], xyz, -1.))
        captions.append(f"{score['hits']:,} hits   ·   {score['distant']:,} distant faces")
    surfaces.append(truth)
    captions.append(f"{score['target_faces']:,} reference cells   ·   {um:g} µm")
    changes = after["changes"]
    distances = [np.linalg.norm(np.subtract(c["edited"], c["original"])) for c in changes]
    idx = int(np.argmax(distances))
    loc = changes[idx]
    r, c = loc["row"], loc["col"]
    if not np.array_equal(data["xyz"][r, c], loc["original"]):
        raise ValueError("Different initial point")
    width, height = W/20., 14.
    x = float(np.clip(c-width/2, 0, truth.shape[1]-1-width))
    y = float(np.clip(r-height/2, 0, truth.shape[0]-1-height))
    roi = x, y, x+width, y+height
    raw, origin, z = xy_crop(reader, loc["edited"], W, 198)
    img = Image.new("RGB", (WIDTH, 778), PAPER)
    pen = ImageDraw.Draw(img)

    def label(x, y, msg, size=16, color=INK, bold=False):
        if pen.textlength(msg, font=font(size, bold)) > WIDTH-PAD-x:
            raise ValueError("Label exceeds available width")
        pen.text((x, y), msg, fill=color, font=font(size, bold))

    label(PAD, 17, "PHerc0800    /    Simulated review of a sparse reconstruction", 23, INK, True)
    label(PAD, 56, f"{log['fixed']} landmarks     ·     {log['requests']} checks     ·     {log['edits']} moved points"
          f"     ·     Largest move {distances[idx]:.1f} voxels at row {r}, column {c}", 16, MUTED)
    label(PAD, 448, f"Native XY at Z {z} through the revised marker     ·     "
          f"X {origin[0]}–{origin[0]+W-1}     ·     Y {origin[1]}–{origin[1]+197}", 16, MUTED)
    for i, (grid, color, name, description) in enumerate(zip(
            surfaces, COLORS, ("Initial proposal", "After simulated review", "Public mesh"), captions)):
        left = PAD+(W+GAP)*i
        label(left, 101, name, 20, color, True)
        label(left, 132, description, 15, MUTED)
        img.paste(surface(grid, reader, roi, (W, 280)), (left, 158))
        xmark, ymark = left+(c-x)*20., 158+(r-y)*20.
        if left+11 <= xmark <= left+W-11 and 169 <= ymark <= 427:
            for a in range(0, 360, 90):
                pen.arc((xmark-10, ymark-10, xmark+10, ymark+10), a+15, a+75, color, 2)
        img.paste(overlay(raw, origin, z, grid, color), (left, 478))
    label(PAD, 693, f"Upper row samples the CT on each surface. Window {LOW}–{HIGH} everywhere. "
          "The same grid index can have different XYZ positions.", 15, MUTED)
    label(PAD, 722, "Lower row shows the same unwarped XY slice with mesh intersections. Counts refer to the full 60 × 60 crop.", 15, MUTED)
    label(PAD, 746, "The reference supplied the simulated adjustments. A distant face is at least eight native voxels from the public mesh.", 15, MUTED)
    return img


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--meshes", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    img = panel(args)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("xb") as file:
        img.save(file, "PNG", optimize=True)


if __name__ == "__main__":
    main()
