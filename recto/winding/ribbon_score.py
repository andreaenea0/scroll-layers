# SPDX-License-Identifier: MIT
"""Measure known sign shapes on a continuous flattened estimate after reading."""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from recto.winding.ink_signs import box_grid
from recto.winding.sign_judge import test, gray, predictor
from recto.winding.transfer_846b import Page
from . import ribbon_846b as reference, ribbon_graph as flow, ribbon_flat as flat


def evaluate(rows, logp):
    def group(indices):
        ids = np.asarray(indices, int)
        return test([rows[k] for k in ids], np.asarray(logp)[ids], 0)

    return dict(
        all=test(rows, logp),
        confirmed=group([i for i, r in enumerate(rows) if "Koenders" in r["read_by"]]),
        lines={
            str(k): group([i for i, r in enumerate(rows) if int(r["line"]) == k])
            for k in sorted({int(r["line"]) for r in rows})
        },
    )


def locations(page, grid, rows):
    result = []
    for r in rows:
        shape, loc = box_grid(r["box_yx"])
        pos, _, ok = page.points(loc)
        ok &= np.isfinite(pos).all(-1)
        pix = grid.project(np.where(ok[:, None], pos, grid.f.center))
        pix[~ok] = np.nan
        result.append((tuple(map(int, shape)), loc, pix))
    return result


def take(field, at, shape):
    good = np.isfinite(at).all(-1)
    samples = ndi.map_coordinates(
        field, np.where(good[:, None], at, -1.0).T, order=1, mode="constant", cval=np.nan, output="f4"
    )
    return samples.reshape(shape)


def crops(page, grid, rows, views, control):
    from PIL import Image

    out = {k: [] for k in ("center", "minus12", "plus12", "constant", "known_surface", "hand")}
    with np.load(control, allow_pickle=False) as b:
        known = b["forward"].astype("f4") + b["reverse"].astype("f4")
        known[~b["valid"].astype(bool)] = np.nan
    hand = np.asarray(Image.open(page.paths["ink.png"]).convert("L"), dtype="f4")
    if np.count_nonzero(hand) != 1583046:
        raise ValueError("Check published mask")
    for shape, loc, pix in locations(page, grid, rows):
        for k, field in zip(("center", "minus12", "plus12"), views):
            out[k].append(take(field, pix, shape))
        out["constant"].append(np.zeros(shape, dtype="f4"))
        out["known_surface"].append(take(known, loc, shape))
        out["hand"].append(take(hand, loc, shape))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("graph_scores", type=Path)
    parser.add_argument("known", type=Path)
    parser.add_argument("script", type=Path)
    parser.add_argument("judge", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    page = Page(args.source)
    rows = [dict(r, canvas_id=1, scroll=page.scroll) for r in page.rows if int(r["line"]) in (2, 3)]
    if len(rows) != 16 or sum("Koenders" in r["read_by"] for r in rows) != 11:
        raise ValueError("Check sign set")
    with np.load(args.graph_scores, allow_pickle=False) as a:
        if a["shifts"].tolist() != [0, -12, 12]:
            raise ValueError("Check control order")
        summary = json.loads(str(a["summary"]))
        h = a["graph"]
        if hashlib.sha256(h.tobytes()).hexdigest() != summary["graph"]:
            raise ValueError("Check graph")
        cfg = json.loads((args.work / "mid5.json").read_text())
        if not np.array_equal(h, np.load(args.work / "graph.npy")):
            raise ValueError("Check graph file")
        grid = flat.Map(flow.Frame(cfg, 4), h)
        v = a["values"]
        if v.shape != (3, *grid.shape) or not np.all(np.isfinite(v) == np.isfinite(v[0])):
            raise ValueError("Common support required")
        data = crops(page, grid, rows, v, args.known)
    del page, grid, v
    all_images = [gray(im) for images in data.values() for im in images]
    judge = predictor(args.script, args.judge, args.threads)
    responses = np.asarray(judge(all_images)).reshape(len(data), len(rows), 24)
    result = {}
    for (name, images), logp in zip(data.items(), responses):
        n = sum(im.size for im in images)
        valid = sum(int(np.isfinite(im).sum()) for im in images)
        worst = float(min(np.isfinite(im).mean() for im in images))
        result[name] = dict(**evaluate(rows, logp), box_pixels=n, present=valid, least_covered=worst)
    print(
        json.dumps(
            dict(summary=summary, geometry=reference.compare(args.reference, args.work), results=result),
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
