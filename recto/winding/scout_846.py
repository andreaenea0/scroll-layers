"""Retrospective search from 26 box guides on one public WSM surface, geometry only."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import scout

DIGEST = "4573ccb46d22140e67bb8ad8c0c27524c08149dc049da7dcf4b696bf8434ab68"
BUDGET = (5, 10, 20, 40)
SIDE = 384


def split(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("Check boxes against pinned public release")
    boxes = json.loads(data)
    known = [row["box_yx"] for row in boxes if "prelim" not in row["note"].lower()]
    late = [row for row in boxes if "prelim" in row["note"].lower()]
    sure = [row for row in late if row["certainty"] == "sure"]
    if (len(known), len(late), len(sure)) != (26, 41, 22):
        raise ValueError("Check split")
    return np.array(known), {
        k: np.array([r["box_yx"] for r in group]) for k, group in [("sure", sure), ("all", late)]
    }


def strict(page, a, b, pitch_um=9.362):
    # Use the actual external triage implementation on both whole directions.
    from flfn.triage import triage

    res = triage(a, b, pitch_um, model="argus-v3")
    points = []
    for row in res["shape_list"]:
        if row["strict"]:
            i, j, k, l = row["box"]
            y, x = (i + j - 1) * 0.5, (k + l - 1) * 0.5
            if page.mask[int(y), int(x)]:
                points.append([y, x])
    votes = np.zeros(len(page.centers))
    for p in points:
        m = p - page.centers
        votes += np.all((m >= -page.side / 2) & (m < page.side / 2), axis=1)
    return votes, dict(total=res["strict"], remaining=len(points), direction=res["inked"])


def plans(a, b, mask, known):
    page = scout.Page(a, b, mask, known, SIDE)
    sizes = [(page.area * i) // (100 * SIDE * SIDE) for i in BUDGET]
    intensity = page.mean(page.raw)
    strict_counts, ref = strict(page, a, b)
    scores = dict(
        proximity=page.near,
        intensity=intensity,
        strict=strict_counts + 0.5 * intensity,
        scout=page.focus(),
    )
    visits = {m: page.rank(s, max(sizes))[0] for m, s in scores.items()}
    return page, sizes, ref, visits


def distances(centers, boxes, side):
    a = boxes[:, :2]
    b = boxes[:, 2:]
    target = (a + b) * 0.5
    delta = target[:, None] - centers[None, :]
    match = ((delta >= -side * 0.5) & (delta < side * 0.5)).all(-1)
    dims = np.minimum(b[:, None], centers[None] + side // 2) - np.maximum(
        a[:, None], centers[None] - side // 2
    )
    span = (np.maximum(0, dims).prod(-1)) / (b - a).prod(-1)[:, None]
    return int(match.any(-1).sum()), int((span >= 0.5).any(-1).sum())


def evaluate(page, sizes, ref, visits, held):
    out = dict(
        unknown_pixels=page.area,
        tile_side=SIDE,
        reverse_on_guides=page.flip,
        budgets=sizes,
        strict=ref,
    )
    for k, target in held.items():
        b = scout.bounds(target, page.shape)
        y, x = np.floor((b[:, 2:] + b[:, :2]) * 0.5).astype(int).T
        results = {}
        for m, v in visits.items():
            results[m] = [
                dict(percent=p, used=len(v[:n]), hits=distances(v[:n], b, SIDE))
                for p, n in zip(BUDGET, sizes)
            ]
        out[k] = dict(eligible=int(page.mask[y, x].sum()), total=len(b), results=results)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("maps", type=Path)
    p.add_argument("boxes", type=Path)
    p.add_argument("--guides", type=Path, help="Save only the 26 guide rectangles for local use")
    a = p.parse_args()
    known, held = split(a.boxes)
    if a.guides:
        with a.guides.open("x") as f:
            np.savetxt(f, known, delimiter=",")
    get = plans(*scout.maps(a.maps), known)
    print(json.dumps(evaluate(*get, held), allow_nan=False))


if __name__ == "__main__":
    main()
