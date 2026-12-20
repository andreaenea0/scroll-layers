"""Render paired native surface and transverse CT views of the winding test."""

import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from recto.stack.input import Scan, measure
from recto.stack.layer_test import candidates, evaluate_mesh
from recto.stack.ridge import STEP
from recto.winding.data import sample, sha
from recto.winding.panels import grey, overlay, xy
from recto.winding.restore import inputs

# Index, row and column in the subdivided grid, eligible rays in the window,
# and the ATLAS crossing used to center the raw CT section.
CENTERS = [
    [24, 724, 581, 3512, 3572.59705, 4262.53916, 6370.60244],
    [29, 707, 748, 3483, 3325.59954, 4341.27985, 6247.61827],
    [32, 277, 450, 4841, 3762.32428, 2553.68486, 3602.4689],
    [47, 332, 181, 322, 3710.50668, 2416.55792, 4863.14771],
    [51, 153, 221, 238, 1596.63892, 3830.63561, 3935.87514],
    [57, 222, 676, 4547, 2874.03861, 2017.94021, 3273.36631],
]
COLORS = {"local": "#ffc866", "review": "#80cfff", "ridge": "#62ecbb", "local_ridge": "#c6adff"}


def render(v, i, meshes, folder):
    _, r, c, count, *center = next(t for t in CENTERS if t[0] == i)
    w, h = 640, 400
    y, x = np.indices((h, w))
    rr = r / STEP + (y + 0.5 - h / 2) / 20
    cc = c / STEP + (x + 0.5 - w / 2) / 20
    plane = xy(v, np.array(center), width=w // 2, height=h // 2)
    result = dict(index=i, start=[r, c], target=center, eligible=count, views={})
    folder.mkdir(exist_ok=True, parents=True)
    for k, color in COLORS.items():
        q = meshes[k]
        pos, valid = evaluate_mesh(q, rr, cc, STEP if k.endswith("ridge") else 1)
        raw = np.zeros((h, w), np.uint8)
        raw[valid] = grey(sample(v, "raw", pos[valid]))
        section = overlay(plane, q, color)
        # A small open circle at the ATLAS point. It is not part of the trace.
        draw = ImageDraw.Draw(section)
        x0, y0 = np.rint((np.asarray(center[:2]) - plane[1] + 0.5) * 2).astype(int).tolist()
        box = (x0 - 10, y0 - 10, x0 + 10, y0 + 10)
        draw.ellipse(box, outline="#142336", width=4)
        draw.ellipse((x0 - 9, y0 - 9, x0 + 9, y0 + 9), outline="#ffffff", width=2)
        name = f"ridge-{i}-{k}"
        Image.fromarray(raw).save(folder / (name + "-surface.png"))
        section.save(folder / (name + "-xy.png"))
        result["views"][k] = dict(file=name, points=int(valid.sum()), mesh=sha(q))
    (folder / f"ridge-{i}.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, choices=[r[0] for r in CENTERS])
    parser.add_argument("out", type=Path)
    parser.add_argument("--ct", type=Path)
    inputs(parser)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new output directory")
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, ct=args.ct, m7=args.m7)
    f = measure(v, args.index - 1, args.index + 1, 1)[0]
    print(json.dumps(render(v, args.index, candidates(v, f), args.out), indent=2))


if __name__ == "__main__":
    main()
