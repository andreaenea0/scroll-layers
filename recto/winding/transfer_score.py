# SPDX-License-Identifier: MIT
"""Aggregate sign recognition on David de Meij's annotated 846B page. No readings."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from .ink_signs import box_grid
from .sign_judge import test, gray, predictor
from .transfer_846b import Page

CONFIG = {
    "point": ("points", "curved"),
    "point_plane": ("points", "plane"),
    "square_tangent_known": ("oriented", "curved"),
    "oriented": ("oriented", "curved"),
    "plane": ("oriented", "plane"),
    "minus4": ("oriented", "minus4"),
    "plus4": ("oriented", "plus4"),
    "constant": ("oriented", "plane"),
}


def readout(rows, predict, crops):
    if len(crops) != len(rows):
        raise ValueError("Check sign count")
    scores = predict([gray(a) for a in crops])
    subset = [i for i, r in enumerate(rows) if "Koenders" in r["read_by"]]
    if len(subset) != 20:
        raise ValueError("Check confirmed subset")
    a = test(rows, scores)
    b = test([rows[k] for k in subset], np.asarray(scores)[subset], 0)
    if a["pairs"] != 987:
        raise ValueError("Check number of pairs")
    return dict(all=a, confirmed=b)


def controls(page, rows, maps, predict):
    from PIL import Image
    mask = np.asarray(Image.open(page.paths["ink.png"]).convert("L"), dtype="f4")
    if np.count_nonzero(mask) != 1583046:
        raise ValueError("Unexpected hand mask")
    with np.load(maps, allow_pickle=False) as data:
        raw = data["forward"].astype("f4") + data["reverse"].astype("f4")
        raw[~data["valid"].astype(bool)] = np.nan
    result = {}
    for kind, a in (("hand", mask), ("known_surface", raw)):
        images = []
        for r in page.rows:
            shape, samples = box_grid(r["box_yx"])
            x = ndi.map_coordinates(a, samples.T, order=1, mode="constant", cval=np.nan)
            images.append(x.reshape(shape))
        result[kind] = readout(rows, predict, images)
    return result


def compare(rows, predict, folder):
    result = {}
    for name, (mode, method) in CONFIG.items():
        images = []
        failures = 0
        for i in range(len(rows)):
            path = folder / mode / f"{i:02d}"
            if name == "square_tangent_known":
                path = path / "square"
            with np.load(path / f"00-{method}.npz", allow_pickle=False) as data:
                m = data["score"]
                if m.ndim != 2 or max(m.shape) != 128 or not np.isfinite(m).all():
                    raise ValueError("Check sign score")
                if mode == "points" and m.shape != (128, 128):
                    raise ValueError("Expected fixed square")
                images.append(np.zeros_like(m) if name == "constant" else m)
                failures += int(data["failed"])
        result[name] = dict(**readout(rows, predict, images), failures=failures)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("script", type=Path)
    parser.add_argument("judge", type=Path)
    parser.add_argument("--threads", type=int, default=2)
    kind = parser.add_mutually_exclusive_group(required=True)
    kind.add_argument("--controls", type=Path, help="Precomputed Scout page.npz")
    kind.add_argument("--predictions", type=Path)
    a = parser.parse_args()
    page = Page(a.source)
    rows = [dict(r, canvas_id=1, scroll=page.scroll) for r in page.rows]
    predict = predictor(a.script, a.judge, a.threads)
    if a.controls:
        result = controls(page, rows, a.controls, predict)
    else:
        result = compare(rows, predict, a.predictions)
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
