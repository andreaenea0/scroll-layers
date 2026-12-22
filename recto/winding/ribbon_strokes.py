# SPDX-License-Identifier: MIT
"""Agreement with hand-painted ink inside complete annotated boxes on 846B.

Run this after reconstructing the two charts, with no center or label input.
Hand-painted rasters and the published mesh are used only for evaluation.
"""
import argparse, json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from . import ribbon_bracket as source

NAMES = ("center", "minus12", "plus12", "known_mesh")


def pairs(y, v, ok):
    """Credit only correctly ordered pairs with two valid endpoints. Half for ties."""
    p = v[y & ok]
    b = np.sort(v[~y & ok])

    def rank(which):
        return int(np.searchsorted(b, p, side=which).sum(dtype=np.int64))

    wins = (rank("left") + rank("right")) * 0.5
    n = int(y.sum())
    total = n * (y.size - n)
    if not total:
        raise ValueError("Check empty box or missing class")
    avail = int(p.size * b.size)
    return dict(
        pairs=total,
        supported=avail,
        wins=wins,
        credit=wins / total,
        conditional=wins / avail if avail else None,
    )


def close_pairs(y, v, ok):
    total = avail = 0
    wins = 0.0
    for a, b in [(np.s_[:-32, :], np.s_[32:, :]), (np.s_[:, :-32], np.s_[:, 32:])]:
        diff = y[a] != y[b]
        keep = diff & ok[a] & ok[b]
        d = np.where(y[a], v[a] - v[b], v[b] - v[a])[keep]
        total += int(diff.sum())
        avail += int(keep.sum())
        wins += float((d > 0).sum() + 0.5 * (d == 0).sum())
    if not total:
        raise ValueError("No crossing pairs")
    return dict(
        pairs=total,
        supported=avail,
        wins=wins,
        credit=wins / total,
        conditional=wins / avail if avail else None,
    )


def sign(page, row, mask, known, grid, raw):
    coords = np.array(row["box_yx"]).reshape(2, 2)
    if not np.all(coords == coords.astype(int)):
        raise ValueError("Expected integer coordinates")
    a, b = coords.astype(int)
    if np.any(a < 0) or np.any(b > np.array(mask.shape)) or np.any(b > np.array(known.shape)):
        raise ValueError("Check box")
    sl = np.s_[a[0] : b[0], a[1] : b[1]]
    y = mask[sl]
    pixels = np.indices(y.shape).reshape(2, -1).T + a
    iy, ix = np.floor(pixels * page.scale).astype(int).T
    if np.any(iy + 1 >= page.grid.shape[0]) or np.any(ix + 1 >= page.grid.shape[1]):
        raise ValueError("Outside grid")
    zyx, _, ok = page.points(pixels)
    for j in (0, 1):
        for k in (0, 1):
            r = page.grid[iy + j, ix + k]
            ok &= (np.isfinite(r) & (r >= 0)).all(axis=1)
    uv = grid.project(zyx)
    maps = [
        ndi.map_coordinates(v, uv.T, order=1, mode="constant", cval=np.nan, output=np.float64).reshape(
            y.shape
        )
        for v in raw
    ]
    support = ok.reshape(y.shape) & np.isfinite(maps).all(axis=0)
    frame = grid.f
    q = (zyx - frame.center) @ frame.axes.T
    depth = source.graph.interp(grid.h, (q[:, :2] - frame.lo) / frame.step)
    strict = support & (np.abs(q[:, 2] - depth).reshape(y.shape) <= 4)
    result = dict(
        line=int(row["line"]),
        position=int(row["position_in_line"]),
        confirmed="Koenders" in row["read_by"],
        pixels=y.size,
        positive=int(y.sum()),
        reference=int(ok.sum()),
        support=int(support.sum()),
        strict=int(strict.sum()),
    )
    for name, value in zip(NAMES, [*maps, known[sl]]):
        mesh = name == "known_mesh"
        have = ok.reshape(y.shape) & np.isfinite(value) if mesh else support
        result[name] = dict(primary=pairs(y, value, have), near=close_pairs(y, value, have))
        if not mesh:
            result[name]["strict"] = pairs(y, value, strict)
    return result


def summarize(rows):
    if not rows:
        return None

    def compare(r):
        return r["center"]["primary"]["credit"] > max(r[n]["primary"]["credit"] for n in NAMES[1:3])

    wins = sum(compare(r) for r in rows)
    out = dict(signs=len(rows), wins=wins)
    for kind in ("primary", "near", "strict"):
        out[kind] = {}
        for name in NAMES[: 3 if kind == "strict" else 4]:
            stats = [r[name][kind] for r in rows]
            s = [r["conditional"] for r in stats if r["conditional"] is not None]
            out[kind][name] = dict(
                credit=float(np.mean([r["credit"] for r in stats])),
                conditional=float(np.mean(s)) if s else None,
                conditional_signs=len(s),
            )
    score = out["primary"]
    out["pass_rectangle"] = wins > len(rows) / 2 and score["center"]["credit"] > max(
        0.65, score["minus12"]["credit"], score["plus12"]["credit"]
    )
    return out


def evaluate(chart, ref, scout, work, score):
    page = source.Page(ref)
    with Image.open(page.paths["ink.png"]) as f:
        mask = np.asarray(f.convert("L")) > 0
    if mask.sum() != 1583046:
        raise ValueError("Check hand mask")
    with np.load(scout, allow_pickle=False) as f:
        known = f["forward"].astype(np.float32)
        known += f["reverse"]
        known[~f["valid"].astype(bool)] = np.nan
    cfg = json.loads((work / "mid5.json").read_text())
    with np.load(score, allow_pickle=False) as data:
        source.validate(data, chart)
        grid = source.flat.Map(source.graph.Frame(cfg, 4), data["graph"])
        raw = data["values"]
        if raw.shape != (3, *grid.shape):
            raise ValueError("Check image dimensions")
    rows = [
        sign(page, r, mask, known, grid, raw) for r in page.rows if int(r["line"]) in source.CONFIG[chart]
    ]
    if len(rows) != {"ordinal": 16, "lower": 15}[chart]:
        raise ValueError("Missing signs")
    return dict(
        chart=chart,
        fields=source.digest(raw),
        graph=source.HASHES[chart],
        overall=summarize(rows),
        confirmed=summarize([r for r in rows if r["confirmed"]]),
        signs=rows,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("chart", choices=["ordinal", "lower"])
    for k in ("ref", "scout", "work", "score"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    print(json.dumps(evaluate(**vars(a)), allow_nan=False))


if __name__ == "__main__":
    main()
