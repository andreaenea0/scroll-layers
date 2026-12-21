"""Test single-landmark M7 sampling on the published PHerc. 139 ink labels."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from recto.stack.input import Scan
from recto.stack.layer_test import PLAN, SITES, load_reader, predict

from .anchor import ensure, flatfield, layers, pick
from .chart_reader import label_points, score, xy_frame
from .data import read_xyz, source_file
from .restore import inputs
from .solver import frame, inside
from .sweep import CENTER, compile_sweep

HOLD = json.loads(Path(__file__).with_name("anchor-sites.json").read_text())


def offset(winding):
    """The transferred T2 mesh samples the center of a 4 by 4 region of the January mesh."""
    return 7.5 if str(winding) in HOLD["aligned"] else 0.0


def cases(group):
    if group == "original":
        return SITES
    return [
        (v["site"], v["winding"], v["row"], v["col"], v["supervised"], v["ink"])
        for v in HOLD["sites"]
        if v["labels"] == group
    ]


def reference(v, i, root=None):
    if str(i) in HOLD["aligned"]:
        return v.grid(i)[0]
    path = PLAN["scans"][f"w{i:03d}"]["mesh"]
    if root is not None:
        return read_xyz(root / path)
    for name in ("x.tif", "y.tif", "z.tif"):
        source_file(path + "/" + name, v.cache, v.online)
    return read_xyz(v.cache / path)


def read_labels(root, w):
    import zarr

    i = str(w)
    native = i not in HOLD["aligned"]
    tag = f"w{w:03d}" if native else HOLD["aligned"][i]
    prefix = (
        PLAN["scans"][tag]["labels"]
        if native
        else "ink_9um/labels/aligned-scrollprizeorg-21slices/" + tag
    )

    def plane(name):
        p = root / prefix / (tag + "_" + name + ".zarr") / "0"
        a = np.ascontiguousarray(zarr.open_array(str(p), mode="r")[14 if native else 10])
        if not native and hashlib.sha256(a).hexdigest() != HOLD["plane_sha256"][tag + "_" + name]:
            raise ValueError("Check aligned annotation plane")
        return a

    return plane("supervision_mask"), plane("inklabels")


def crop(labels, site):
    j, _, y, x, m, k = site
    ind = np.s_[y - 160 : y + 160, x - 160 : x + 160]
    v = labels[0][ind] > 0
    ink = labels[1][ind][v] > 0
    if j >= 30 and (int(v.sum()), int(ink.sum())) != (m, k):
        raise ValueError("Check label crop")
    return v, ink


def reference_score(v, net, site, ref, mask, ink):
    """Separate control using the entire registered surface and direct UV lookup."""
    from sklearn.metrics import average_precision_score, roc_auc_score

    _, i, y, x, *_ = site
    y, x = y - offset(i), x - offset(i)
    r, c = np.indices((384, 384), dtype=float)
    a, b = r + y - 191.5, c + x - 191.5
    p = label_points(ref, a, b)
    ok = inside(p) & (label_points(inside(ref)[..., None], a, b)[..., 0] > 0.99999)
    p[~ok] = -1
    n = frame(p, ok, 2)
    ok &= np.linalg.norm(n, axis=-1) > 0.99
    if np.median((n[ok, :2] * (p[ok, :2] - CENTER)).sum(1)) < 0:
        n = -n
    values = predict(net, layers(v, p, n, ok), ok)[32:-32, 32:-32][mask]
    return dict(
        supported=int((values >= 0).sum()),
        ap=float(average_precision_score(ink, values)),
        auc=float(roc_auc_score(ink, values)),
    )


def evaluate(root, site, v, net, ref, labels, lines=None):
    j, i, y, x, *_ = site
    y, x = y - offset(i), x - offset(i)
    landmark = label_points(ref, np.array([y]), np.array([x]))[0]
    chart, meta = pick(root, landmark, lines)
    valid, ink = crop(labels, site)
    report = dict(
        site=j, winding=i, accepted=chart is not None, supervised=len(ink), ink=int(ink.sum())
    )
    if j >= 30:
        report["reference"] = reference_score(v, net, site, ref, valid, ink)
    if chart is None:
        return report
    report.update(meta)
    p, n, ok = xy_frame(chart, landmark, meta["column"])
    smooth, m = flatfield(p, n, ok)
    answers = {
        "raw": predict(net, layers(v, p, n, ok), ok),
        "smooth": predict(net, layers(v, smooth, m, ok), ok),
    }
    r, c = np.where(valid)
    points = label_points(ref, r + y - 159.5, c + x - 159.5)
    if np.min(points) <= 0:
        raise ValueError("Invalid reference")
    report.update(valid_pixels=int(ok.sum()), **score(chart, landmark, points, ink, answers))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=["original", "native", "aligned"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--survey", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument(
        "--mesh", type=Path, help="Existing native mesh root as in the Reader V4 protocol"
    )
    parser.add_argument("--build", action="store_true")
    inputs(parser)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    if args.build:
        compile_sweep()
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    net = load_reader(args.weights)
    current = None
    for site in cases(args.group):
        j, i, y, x, *_ = site
        if current != i:
            ref = reference(v, i, args.mesh)
            labels = read_labels(args.labels, i)
            current = i
        ensure(
            v,
            args.survey,
            label_points(ref, np.array([y - offset(i)]), np.array([x - offset(i)]))[0],
        )
        out = evaluate(args.survey, site, v, net, ref, labels)
        file = args.out / f"{j}.json"
        file.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(file, flush=True)


if __name__ == "__main__":
    main()
