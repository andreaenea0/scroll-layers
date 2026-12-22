# SPDX-License-Identifier: MIT
"""Post hoc controls for missing pixels and the reference warp in the ribbon test."""
from pathlib import Path
import numpy as np
import sys, json
from .ribbon_score import locations, take, evaluate, gray, predictor, flow, flat, Page, crops


def extra(page, grid, rows, views, control):
    regular = crops(page, grid, rows, views, control)
    items = {
        "mask": [],
        "known_matched": [],
        "center_matched": [],
        "rect": [],
        "rect_minus12": [],
        "rect_plus12": [],
    }
    fractions = []
    for i, (shape, loc, pix) in enumerate(locations(page, grid, rows)):
        c = regular["center"][i]
        k = regular["known_surface"][i]
        present = np.isfinite(c)
        both = present & np.isfinite(k)
        items["mask"].append(present.astype("f4"))
        items["known_matched"].append(np.where(both, k, np.nan))
        items["center_matched"].append(np.where(both, c, np.nan))
        fractions.append(float(present.mean()))
        # Evaluation only. Re-center the published rectangle using one point.
        # Keep its pixel extent. Use the fixed row and column of the flattened image.
        center = loc.mean(0, keepdims=True)
        pos, _, ok = page.points(center)
        if ok[0]:
            anchor = grid.project(pos)
            target = loc - center + anchor
        else:
            target = np.full_like(loc, np.nan)
        for key, v in zip(("rect", "rect_minus12", "rect_plus12"), views):
            items[key].append(take(v, target, shape))
    return items, fractions


def main():
    source, work, scores, known, script, judge = map(Path, sys.argv[1:])
    page = Page(source)
    rows = [dict(r, canvas_id=1, scroll=page.scroll) for r in page.rows if int(r["line"]) in (2, 3)]
    if len(rows) != 16:
        raise ValueError("Check sign set")
    cfg = json.loads((work / "mid5.json").read_text())
    with np.load(scores) as f:
        grid = flat.Map(flow.Frame(cfg, 4), f["graph"])
        fields = f["values"]
        if f["shifts"].tolist() != [0, -12, 12] or not np.all(
            np.isfinite(fields) == np.isfinite(fields[0])
        ):
            raise ValueError("Check controls")
        items, fracs = extra(page, grid, rows, fields, known)
    del page, grid, fields
    model = predictor(script, judge, 1)
    x = [gray(im) for ims in items.values() for im in ims]
    results = {}
    for (name, ims), lp in zip(items.items(), np.asarray(model(x)).reshape(len(items), 16, 24)):
        results[name] = dict(
            **evaluate(rows, lp),
            valid=sum(int(np.isfinite(im).sum()) for im in ims),
            total=sum(im.size for im in ims)
        )
    print(
        json.dumps(
            dict(
                results=results,
                coverage_quantiles=np.percentile(fracs, [0, 25, 50, 75, 100]).tolist(),
                under_half=sum(v < 0.5 for v in fracs),
            ),
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
