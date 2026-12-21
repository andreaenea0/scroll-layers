"""Rank windows before opening the PHerc. 343 evaluation file. No guide boxes."""

import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
from . import scout
from .scout_846 import BUDGET, SIDE, distances, strict

DIGEST = "d431a5db05dccc811d2fbf5205c1c068c9121a46d7a676ef1967f4c192d3aad1"


def known_sites(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("Check the original raw-frame box file")
    doc = json.loads(data)
    if doc["frame"] != "raw" or len(doc["letters"]) != 18:
        raise ValueError("Unexpected frame or site count")
    return np.array([b["box"] for b in doc["letters"]], float)[:, [1, 0, 3, 2]]


def propose(a, b, mask):
    if mask.shape != (2541, 6701):
        raise ValueError("Expected first through last mesh node on the original raw grid")
    page = scout.Page(a, b, mask, [], SIDE)
    sizes = [(int(page.area) * p) // (100 * SIDE * SIDE) for p in BUDGET]
    intensity = page.mean(page.raw)
    votes, ref = strict(page, a, b, pitch_um=8.640)
    scores = dict(intensity=intensity, strict=votes + 0.5 * intensity, scout=page.focus())
    visits = {m: page.rank(s, max(sizes))[0] for m, s in scores.items()}
    return page, sizes, ref, visits


def evaluate(page, sizes, ref, visits, boxes):
    target = scout.bounds(boxes, page.shape)
    centers = (target[:, :2] + target[:, 2:]) * 0.5
    y, x = np.floor(centers).astype(int).T
    out = dict(
        unknown_pixels=page.area,
        tile_side=SIDE,
        reverse_on_page=page.flip,
        budgets=sizes,
        strict=ref,
        eligible=int(page.mask[y, x].sum()),
        total=len(boxes),
    )
    out["results"] = {}
    for m, points in visits.items():
        out["results"][m] = [
            dict(percent=p, used=len(points[:n]), hits=distances(points[:n], target, SIDE))
            for p, n in zip(BUDGET, sizes)
        ]
    # Pixel centers in a half-sample renderer can differ by half a pixel per axis.
    saved = {}
    for m, points in visits.items():
        values = [
            distances(points[: sizes[2]], target + np.tile([dy, dx], 2), SIDE)[0]
            for dy in (-0.5, 0, 0.5)
            for dx in (-0.5, 0, 0.5)
        ]
        saved[m] = [min(values), max(values)]
    out["half_pixel_sensitivity_20"] = saved
    rng = np.random.default_rng(41343)
    null = []
    for i in range(250):
        pts, _ = page.rank(rng.random(len(page.centers)), max(sizes))
        null.append([distances(pts[:n], target, SIDE)[0] for n in sizes])
    out["random_250"] = dict(
        mean=np.mean(null, axis=0).tolist(),
        quantile_05_50_95=np.quantile(null, [0.05, 0.5, 0.95], axis=0, method="nearest").tolist(),
    )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("maps", type=Path)
    p.add_argument("boxes", type=Path)
    args = p.parse_args()
    choice = propose(*scout.maps(args.maps))
    print(json.dumps(evaluate(*choice, known_sites(args.boxes)), allow_nan=False))


if __name__ == "__main__":
    main()
