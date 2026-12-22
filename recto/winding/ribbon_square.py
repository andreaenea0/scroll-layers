# SPDX-License-Identifier: MIT
"""Same square at all published sign centers, no per-sign warp or missing support."""
from pathlib import Path
import numpy as np
from itertools import product
import sys, json, hashlib
from .ribbon_score import take, evaluate, gray, predictor, flow, flat, Page
from .sign_judge import ALPHABET


def paired(rows, lp):
    # Extra matched diagnostic. For each fixed sign, can its assigned identity
    # select the correct depth among the three? Count ties separately.
    labels = np.array([ALPHABET.index(r["letter"]) for r in rows])
    z = lp[:, np.arange(len(rows)), labels]
    # The classifier's contrast between this label and the average rival label
    # removes additive effects shared by every class in that crop.
    z = z - lp.mean(axis=2)
    result = []
    for i in range(3):
        leading = z[i] > np.max(np.delete(z, i, axis=0), axis=0)
        result.append(int(leading.sum()))
    return dict(unique_winners=result, ties=int(len(rows) - sum(result)))


def rectangles(page, grid, rows, views):
    data = {k: [] for k in ("center", "minus12", "plus12", "constant")}
    coords = (np.moveaxis(np.indices((128, 128)), 0, -1).reshape(-1, 2) - 63.5) * (352 / 128)
    for r in rows:
        center = np.reshape(r["box_yx"], (2, 2)).mean(0, keepdims=True) - 0.5
        pos, _, ok = page.points(center)
        if not ok[0]:
            raise ValueError("Missing sign center")
        anchor = grid.project(pos)
        for k, field in zip(("center", "minus12", "plus12"), views):
            image = take(field, coords + anchor, (128, 128))
            if not np.isfinite(image).all():
                raise ValueError("Incomplete 352-square support")
            data[k].append(image)
        data["constant"].append(np.zeros((128, 128), "f4"))
    return data


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "work", "scores", "script", "judge"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--chart", choices=("ct", "ordinal", "lower"), default="ct")
    a = parser.parse_args()
    source, work, scores, script, judge = a.source, a.work, a.scores, a.script, a.judge
    lower = a.chart == "lower"
    lines = (6, 7) if lower else (2, 3)
    count = 15 if lower else 16
    expected = {
        "ct": "f9242f5d180197369c161bc1f1f08f73117535d5abeabbadfad184a961c3ea66",
        "ordinal": "75462b5c0016ff9d663225fb4a7338fc841154afb918a01bd2035ae39a509650",
    }.get(a.chart)
    if lower:
        expected = hashlib.sha256(np.load(work / "ordinal.npy", allow_pickle=False).tobytes()).hexdigest()
    page = Page(source)
    rows = [dict(r, canvas_id=1, scroll=page.scroll) for r in page.rows if int(r["line"]) in lines]
    if len(rows) != count:
        raise ValueError("Check sign set")
    cfg = json.loads((work / "mid5.json").read_text())
    with np.load(scores) as f:
        graph = f["graph"]
        if hashlib.sha256(graph.tobytes()).hexdigest() != expected:
            raise ValueError("Check fixed graph")
        summary = json.loads(str(f["summary"]))
        if summary["valid"] != summary["sites"]:
            raise ValueError("Check full native support")
        grid = flat.Map(flow.Frame(cfg, 4), graph)
        fields = f["values"]
        if f["shifts"].tolist() != [0, -12, 12] or not np.all(
            np.isfinite(fields) == np.isfinite(fields[0])
        ):
            raise ValueError("Check controls")
        items = rectangles(page, grid, rows, fields)
    del page, grid, fields
    model = predictor(script, judge, 1)
    x = [gray(im) for ims in items.values() for im in ims]
    logp = np.asarray(model(x)).reshape(len(items), count, 24)
    results = {name: evaluate(rows, lp) for name, lp in zip(items, logp)}
    print(
        json.dumps(
            dict(
                summary=summary,
                results=results,
                paired=paired(rows, logp[:3]),
                square=352,
                pixels_per_view=count * 128 * 128,
            ),
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
