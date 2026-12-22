# SPDX-License-Identifier: MIT
"""Re-score the original PHerc. 846B variable boxes with stricter XYZ support."""
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
import hashlib, json, sys
from .ribbon_score import Page, flow, flat, locations, take, gray, predictor, evaluate
from .ribbon_order import GRAPH, NAMES


def compare(page_path, work, chart, script, judge):
    page = Page(page_path)
    rows = [dict(r, canvas_id=1, scroll=page.scroll) for r in page.rows if int(r["line"]) in (2, 3)]
    valid = ((page.grid >= 0) & np.isfinite(page.grid)).all(-1).astype(float)

    def check(loc):
        w = ndi.map_coordinates(valid, (loc * page.scale).T, order=1, mode="constant", cval=0.0)
        return w >= 1 - 1.0e-7

    taps = np.array([[0, 0], [4, 0], [-4, 0], [0, 4], [0, -4]])
    at = np.concatenate([np.reshape(r["box_yx"], (2, 2)).mean(0) - 0.5 + taps for r in page.rows])
    info = dict(tap_count=len(at), valid_taps=int(check(at).sum()))
    with np.load(chart, allow_pickle=False) as f:
        h = f["graph"]
        if hashlib.sha256(h.tobytes()).hexdigest() != GRAPH or f["shifts"].tolist() != [0, -12, 12]:
            raise ValueError("Check geometry and controls")
        field = f["values"]
    if not np.all(np.isfinite(field) == np.isfinite(field[0])):
        raise ValueError("Check view support")
    grid = flat.Map(flow.Frame(json.loads((work / "mid5.json").read_text()), 4), h)
    data = {name: [] for name in (*NAMES, "mask")}
    total = present = rejected = mixed = 0
    for shape, loc, pix in locations(page, grid, rows):
        ok = check(loc).reshape(shape)
        total += int(ok.size)
        mixed += int(np.sum(~ok))
        for k, img in zip(NAMES, field):
            y = take(img, pix, shape)
            if k == "center":
                finite = np.isfinite(y)
                present += int(finite.sum())
                rejected += int(np.sum(finite & ~ok))
                data["mask"].append((finite & ok).astype("f4"))
            y[~ok] = np.nan
            data[k].append(y)
    info.update(
        total=total, mixed=mixed, present=present, rejected=rejected, remaining=present - rejected
    )
    if len(rows) != 16 or total != 217088 or present != 170705:
        raise ValueError("Use the original narrow chart")
    del grid, field, valid
    patches = [gray(v) for images in data.values() for v in images]
    digest = hashlib.sha256()
    for patch in patches:
        digest.update(np.asarray(patch.shape, dtype="<u4").tobytes())
        digest.update(patch.tobytes())
    info["input_sha256"] = digest.hexdigest()
    f = predictor(script, judge, 1)
    lp = f(patches).reshape(len(data), len(rows), 24)
    info["score_sha256"] = hashlib.sha256(lp.tobytes()).hexdigest()
    return dict(support=info, results={k: evaluate(rows, v) for k, v in zip(data, lp)})


if __name__ == "__main__":
    if len(sys.argv) != 6:
        raise SystemExit("page-dir upper-work two-lines.npz icdar_train.py judge")
    print(json.dumps(compare(*map(Path, sys.argv[1:])), allow_nan=False))
