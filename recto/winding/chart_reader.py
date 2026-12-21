"""Measure ink ranking using one 3D landmark per previously annotated window."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from recto.stack.input import Scan
from recto.stack.layer_test import PLAN, SITES, predict
from recto.winding.data import read_xyz, sample
from recto.winding.polar import directions
from recto.winding.solver import frame

CHART = "dd4b14df3dbc923524ccca05d85a8539e7774a64ef53646c63f8396b934e1b10"
REPLAY = "2f428ae9daaf24ac917eb101bb72ebc33330b3782ca0b15e479fe612f17c3382"


def load(path):
    with np.load(path, allow_pickle=False) as rec:
        x = rec["radius2"]
        z0 = int(rec["z0"])
        start = int(rec["start"])
        ctr = rec["ctr"]
    if (
        hashlib.sha256(memoryview(x)).hexdigest() not in (CHART, REPLAY)
        or z0 != 1344
        or start != -12126
        or not np.array_equal(ctr, [3100, 3450])
    ):
        raise ValueError("Check full PHerc. 139 trace")
    return x, z0, start, ctr


def label_points(ref, r, c):
    return np.stack(
        [
            map_coordinates(ch, [r / 20, c / 20], order=1)
            for ch in np.moveaxis(ref.astype(float), -1, 0)
        ],
        axis=-1,
    )


def locate(chart, landmark):
    """Select one column using one XYZ point. Never reselect the turn per pixel."""
    x, z0, start, ctr = chart
    d = directions(4096)
    angle = np.arctan2(*(landmark[:2] - ctr)[::-1]) * 4096 / (2 * np.pi)
    j0 = (int(np.rint(angle)) - start) % 4096
    i0 = int(np.rint((landmark[2] - z0) / 2))
    hits = []
    for col in range(j0, x.shape[1], 4096):
        if not 0 <= i0 < len(x):
            continue
        h, w = np.where(x[max(0, i0 - 4) : i0 + 5, max(0, col - 6) : col + 7] > 0)
        if not len(h):
            continue
        h += max(0, i0 - 4)
        w += max(0, col - 6)
        q = np.column_stack([ctr + d[(start + w) % 4096] * x[h, w, None] * 0.5, z0 + h * 2])
        err = np.linalg.norm(q - landmark, axis=-1)
        m = err.argmin()
        hits.append((float(err[m]), int(w[m])))
    return min(hits) if hits else (None, None)


def xy_frame(chart, landmark, col):
    x, z0, start, ctr = chart
    delta = landmark[:2] - ctr
    theta = np.arctan2(delta[1], delta[0])
    radius = np.linalg.norm(delta)
    c = theta * 4096 / (2 * np.pi) - start
    c += 4096 * np.rint((col - c) / 4096)
    i, j = np.indices((384, 384), dtype=float)
    row = (landmark[2] - z0 + i - 191.5) * 0.5
    k = c + (j - 191.5) * 4096 / (2 * np.pi * radius)
    r = np.floor(row).astype(int)
    s = np.floor(k).astype(int)
    ok = (r >= 0) & (s >= 0) & (r + 1 < len(x)) & (s + 1 < x.shape[1])
    r = r.clip(0, len(x) - 2)
    s = s.clip(0, x.shape[1] - 2)
    d = directions(4096)

    def at(r, s):
        return np.concatenate(
            [ctr + d[(start + s) % 4096] * x[r, s, None] * 0.5, (z0 + 2 * r)[..., None]], axis=-1
        )

    ok &= (x[r, s] > 0) & (x[r + 1, s] > 0) & (x[r + 1, s + 1] > 0) & (x[r, s + 1] > 0)
    u, v = (row - r)[..., None], (k - s)[..., None]
    p = (
        (1 - np.maximum(u, v)) * at(r, s)
        + np.maximum(u - v, 0) * at(r + 1, s)
        + np.minimum(u, v) * at(r + 1, s + 1)
        + np.maximum(v - u, 0) * at(r, s + 1)
    )
    n = frame(p, ok, 2)
    ok &= np.linalg.norm(n, axis=-1) > 0.99
    return p, n, ok


def infer(v, net, p, n, ok):
    result = {}
    for shift in (-12, 0, 12):
        depth = shift - (np.arange(-8, 9, dtype=float) + 0.5)
        layers = np.zeros((17, 384, 384), np.uint8)
        if ok.any():
            u = sample(v, "raw", p[ok, None] + n[ok, None] * depth[None, :, None])
            layers[:, ok] = np.rint(u).astype(np.uint8).T
        result[str(shift)] = predict(net, layers, ok)
    return result


def score(chart, landmark, points, ink, answers):
    from sklearn.metrics import average_precision_score, roc_auc_score

    ctr = chart[3]
    delta = landmark[:2] - ctr
    rel = points[:, :2] - ctr
    theta = np.arctan2(delta[0] * rel[:, 1] - delta[1] * rel[:, 0], rel @ delta)
    r = np.rint(191.5 + points[:, 2] - landmark[2]).astype(int)
    c = np.rint(191.5 + np.linalg.norm(delta) * theta).astype(int)
    valid = (r >= 0) & (r < 384) & (c >= 0) & (c < 384)
    scores = {}
    for k, response in answers.items():
        val = np.full(len(ink), -1.0, np.float32)
        val[valid] = response[r[valid], c[valid]]
        scores[k] = dict(
            supported=int((val >= 0).sum()),
            ap=float(average_precision_score(ink, val)),
            auc=float(roc_auc_score(ink, val)),
        )
    return dict(
        supervised=len(ink),
        ink=int(ink.sum()),
        inside=int(valid.sum()),
        unique=int(len(np.unique(r[valid] * 384 + c[valid]))),
        scores=scores,
    )


def evaluate(chart, site, v, net, ref, labels):
    j, i, y, x, _, _ = site
    landmark = label_points(ref, np.array([y]), np.array([x]))[0]
    dist, col = locate(chart, landmark)
    report = dict(site=j, winding=i, nearest=dist, column=col)
    if dist is None or dist > 4:
        report["accepted"] = False
        return report
    p, n, ok = xy_frame(chart, landmark, col)
    answers = infer(v, net, p, n, ok)
    valid, ink = labels(site)
    r, c = np.where(valid)
    points = label_points(ref, r + y - 159.5, c + x - 159.5)
    if np.min(points) <= 0:
        raise ValueError("Invalid reference")
    report.update(
        accepted=True, valid_pixels=int(ok.sum()), **score(chart, landmark, points, ink, answers)
    )
    return report


def main():
    import zarr

    from recto.stack.layer_test import load_reader

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--mesh", type=Path, required=True)
    parser.add_argument("--fetch", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    chart = load(args.chart)
    v = Scan(139, args.fetch, online=True)
    net = load_reader(args.weights)

    def labels(site):
        _, i, y, x, _, _ = site
        w = f"w{i:03d}"

        def plane(name):
            path = args.labels / PLAN["scans"][w]["labels"] / (w + "_" + name + ".zarr") / "0"
            return (
                zarr.open_array(str(path), mode="r")[14, y - 160 : y + 160, x - 160 : x + 160] > 0
            )

        mask = plane("supervision_mask")
        return mask, plane("inklabels")[mask]

    for site in SITES:
        ref = read_xyz(args.mesh / PLAN["scans"][f"w{site[1]:03d}"]["mesh"])
        out = evaluate(chart, site, v, net, ref, labels)
        file = args.out / f"{site[0]}.json"
        file.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(file, flush=True)


if __name__ == "__main__":
    main()
