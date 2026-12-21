"""Run a fixed CT face correction on the same PHerc. 139 ink test windows."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.stack.input import Scan
from recto.stack.layer_test import PLAN, SITES, predict
from recto.stack.refit_test import volume
from recto.winding import drift
from recto.winding.chart_reader import label_points, load, locate, score, xy_frame
from recto.winding.data import read_xyz, sample
from recto.winding.solver import frame


def depth_stack(v, net, p, n, ok):
    depth = -(np.arange(-8, 9, dtype=float) + 0.5)
    layers = np.zeros((17, 384, 384), np.uint8)
    if ok.any():
        u = sample(v, "raw", p[ok, None] + n[ok, None] * depth[None, :, None])
        layers[:, ok] = np.rint(u).astype(np.uint8).T
    return predict(net, layers, ok)


def shifted(v, net, p, n, ok, axis):
    lo = np.floor(p[ok].min(0)).astype(int) - 16
    hi = np.ceil(p[ok].max(0)).astype(int) + 17
    ct = volume(v, lo[::-1], hi[::-1])
    q = np.where(ok[..., None], p, -1).astype("f4")
    out, stats = drift.adjust(q, ct, lo, axis)
    m = frame(out, ok, 2)
    m = np.where((m * n).sum(-1, keepdims=True) < 0, -m, m)
    missing = np.linalg.norm(m, axis=-1) < 0.99
    m[missing] = n[missing]
    stats["normal_fallback"] = int((missing & ok).sum())
    return dict(
        raw=depth_stack(v, net, p, n, ok),
        corrected=depth_stack(v, net, out, m, ok),
        fixed_normals=depth_stack(v, net, out, n, ok),
    ), stats


def evaluate(chart, site, v, net, ref, labels):
    j, i, y, x, _, _ = site
    landmark = label_points(ref, np.array([y]), np.array([x]))[0]
    dist, col = locate(chart, landmark)
    report = dict(site=j, winding=i, nearest=dist, column=col)
    if dist is None or dist > 4:
        report["accepted"] = False
        return report
    p, n, ok = xy_frame(chart, landmark, col)
    answers, stats = shifted(v, net, p, n, ok, chart[3])
    report["motion"] = stats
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
    parser.add_argument("--build", action="store_true")
    args = parser.parse_args()
    if args.build:
        drift.build()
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
