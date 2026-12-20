"""Reproduce the paired full-resolution CT views of the three-sheet test."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.winding.data import read_xyz
from recto.winding.panels import overlay, rays, surface, xy
from recto.winding.solver import bracket
from .input import Scan


# Scroll, central winding, inner grid row and column, VC3D direction.
WINDOWS = [
    (1447, 60, 150, 149, "out"),
    (1447, 60, 99, 269, "out"),
    (1447, 60, 25, 337, "out"),
    (139, 25, 161, 191, "in"),
    (139, 42, 34, 340, "out"),
    (139, 57, 174, 236, "in"),
]


def panel(index, data, folder, vc, out):
    n, i, r, c, side = WINDOWS[index - 1]
    if data.number != n:
        raise ValueError(f"Panel {index} needs scroll {n}")
    lower = data.grid(i - 2)[0]
    upper = data.grid(i + 2)[0]
    f = bracket(lower, upper)
    geometry = rays(f, r, c, step=16, w=42, h=26, max_span=160)
    mid = f["Q"][r, c] + 0.5 * f["N"][r, c] * f["span"][r, c]
    plane = xy(data, mid, width=336, height=208)
    seed = i - 2 if side == "out" else i + 2
    meshes = [
        data.grid(i)[0],
        read_xyz(vc / f"{seed}-{side}-2.tifxyz"),
        read_xyz(folder / "local-2.tifxyz"),
        read_xyz(folder / "layer-2.tifxyz"),
    ]
    out.mkdir(parents=True, exist_ok=True)
    samples = []
    for j, (q, color) in enumerate(zip(meshes, ["#8ad6ec", "#ffc867", "#f99ad1", "#66ecc1"])):
        top, count = surface(data, geometry, q)
        top.save(out / f"stack{index}-surface-{j}.png")
        overlay(plane, q, color).save(out / f"stack{index}-xy-{j}.png")
        samples.append(count)
    desc = dict(
        id=index, scroll=n, winding=i, row=r, column=c, direction=side,
        center=np.rint(mid).astype(int).tolist(), samples=samples,
    )
    (out / f"stack{index}.json").write_text(json.dumps(desc, indent=2) + "\n", encoding="utf-8")
    return desc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, choices=range(1, len(WINDOWS) + 1))
    parser.add_argument("folder", type=Path, help="Three-layer output with controls")
    parser.add_argument("vc", type=Path, help="VC3D outputs for this scroll")
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", required=True, type=Path)
    args = parser.parse_args()
    data = Scan(WINDOWS[args.index - 1][0], args.fetch, online=True)
    print(json.dumps(panel(args.index, data, args.folder, args.vc, args.out)))


if __name__ == "__main__":
    main()
