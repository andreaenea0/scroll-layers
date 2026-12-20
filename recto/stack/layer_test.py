"""Frozen ink ranking test on previously annotated PHerc. 139 regions.

Use the same CT depth axis and fixed 3D correspondence for every method.
No label enters the surface solver, CT sampler or Reader V4 forward pass.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

from recto.stack.input import Scan, measure
from recto.stack.ridge import STEP, refine, seed
from recto.winding.data import read_xyz, sample, sha
from recto.winding.evaluate import baselines
from recto.winding.restore import inputs
from recto.winding.solver import grid, inside, prune, unit

PLAN = json.loads((Path(__file__).parents[1] / "reading-plan.json").read_text(encoding="utf-8"))
# Original case, middle index, native label row/col, frozen lower-grid row/col.
# Cases 16–18 lie in a declined interval. Cases 24–29 are the six follow-ups.
SITES = [
    [0, 35, 896, 1312, 93, 156],
    [1, 35, 1504, 2096, 124, 193],
    [2, 35, 2496, 2448, 174, 209],
    [3, 35, 2512, 752, 171, 128],
    [4, 35, 1872, 2912, 142, 231],
    [5, 35, 2112, 1600, 153, 169],
    [6, 39, 4624, 2656, 111, 123],
    [7, 39, 4096, 4144, 85, 194],
    [8, 39, 4608, 5008, 110, 236],
    [9, 39, 4704, 4192, 115, 197],
    [10, 40, 2384, 2176, 224, 100],
    [11, 40, 832, 7120, 145, 332],
    [12, 40, 3792, 6960, 289, 327],
    [13, 40, 3888, 1728, 296, 79],
    [14, 40, 4272, 4480, 315, 209],
    [15, 40, 2336, 2992, 222, 139],
    [16, 41, 2048, 1936, 102, 98],
    [17, 41, 2064, 784, 102, 43],
    [18, 41, 5360, 4432, 264, 215],
    [19, 44, 4016, 3520, 197, 171],
    [20, 44, 4576, 2192, 224, 107],
    [21, 44, 4624, 3152, 228, 152],
    [22, 44, 4624, 4032, 227, 195],
    [23, 44, 4016, 4336, 197, 210],
    [24, 40, 5728, 3008, 387, 140],
    [25, 40, 1520, 2368, 182, 108],
    [26, 40, 3360, 5856, 269, 274],
    [27, 40, 3248, 4544, 265, 211],
    [28, 40, 3280, 2304, 267, 106],
    [29, 40, 3968, 5296, 299, 249],
]
PITCH = 1.0 / 0.048780741975823265
METHODS = ("midpoint", "local", "review", "ridge", "local_ridge", "lower", "upper")


def load_reader(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != PLAN["weights_sha256"]:
        raise ValueError("Unexpected checkpoint")
    import torch
    from vesuvius.ink_detection.config import InkConfig
    from vesuvius.ink_detection.inference.inference_runtime import TargetModel
    from vesuvius.ink_detection.models.model import make_model

    f = torch.load(path, map_location="cpu", weights_only=True)
    config = InkConfig.from_mapping({k: v for k, v in f["config"].items() if k != "loss"})
    net = make_model(config)
    net.load_state_dict(f["model"], strict=True)
    net.eval()
    return TargetModel(
        net, input_pad_depth_to=getattr(config.model, "input_pad_depth_to", None)
    ).eval()


def geometry(f, y, x):
    """Use one chart on the inner mesh, independent of all proposed outputs."""
    r, c = np.indices((384, 384)).astype(float)
    rr = y + (r - 191.5) / PITCH
    cc = x + (c - 191.5) / PITCH

    def at(field):
        return np.stack(
            [
                map_coordinates(ch, [rr, cc], order=1, mode="constant")
                for ch in np.moveaxis(field.astype(float), 2, 0)
            ],
            axis=-1,
        )

    v = f["active"] & (f["span"] >= 8)
    ok = map_coordinates(v.astype(float), [rr, cc], order=1, mode="constant") > 0.99999
    mid = f["Q"] + f["N"] * (0.5 * f["span"])[..., None]
    return rr, cc, ok, at(mid), unit(at(f["N"]))


def evaluate_mesh(q, rr, cc, scale=1):
    """Exact point on either triangle of a complete cell in the same UV chart."""
    r = rr * scale
    c = cc * scale
    i, j = np.floor(r).astype(int), np.floor(c).astype(int)
    ok = (i >= 0) & (j >= 0) & (i < q.shape[0] - 1) & (j < q.shape[1] - 1)
    i = np.clip(i, 0, q.shape[0] - 2)
    j = np.clip(j, 0, q.shape[1] - 2)
    a, b = q[i, j], q[i + 1, j]
    d, e = q[i + 1, j + 1], q[i, j + 1]
    ok &= inside(a) & inside(b) & inside(d) & inside(e)
    u, v = (r - i)[..., None], (c - j)[..., None]
    pos = (
        (1 - np.maximum(u, v)) * a
        + np.maximum(u - v, 0) * b
        + np.minimum(u, v) * d
        + np.maximum(v - u, 0) * e
    )
    return pos, ok


def render(v, chart, q, scale=1):
    rr, cc, ok, _, direction = chart
    pos, offered = evaluate_mesh(q, rr, cc, scale)
    valid = ok & offered
    z = -(np.arange(-8, 9, dtype=float) + 0.5)
    layers = np.zeros((17, 384, 384), np.uint8)
    if valid.any():
        raw = sample(
            v, "raw", pos[valid][:, None, :] + direction[valid][:, None, :] * z[None, :, None]
        )
        layers[:, valid] = np.rint(raw).astype(np.uint8).T
    return layers, valid


def predict(net, layers, mask):
    import torch

    out = np.full(mask.shape, -1.0, np.float32)
    if not mask.any():
        return out
    a = layers[:, mask].astype(float)
    a = np.clip(a, *np.percentile(a, [1, 99]))
    med = np.median(a)
    mad = np.median(np.abs(a - med))
    if mad <= 0:
        return out
    z = np.zeros_like(layers, dtype=np.float32)
    z[:, mask] = ((a - med) / (1.4826 * mad)).astype(np.float32)
    with torch.inference_mode():
        u = net(torch.from_numpy(z[None, None]))
        if u.shape != (1, 1, 384, 384):
            raise ValueError("Unexpected network output")
        out[mask] = u[0, 0].float().sigmoid().numpy()[mask]
    return out


def evaluate_pixels(ref, valid, ink, site, chart, answers):
    from sklearn.metrics import average_precision_score, roc_auc_score

    j, i, y, x, _, _ = site
    _, _, ok, mid, _ = chart
    rr, cc = np.where(valid)
    target = np.stack(
        [
            map_coordinates(ch, [(rr + y - 159.5) / 20, (cc + x - 159.5) / 20], order=1)
            for ch in np.moveaxis(ref.astype(float), 2, 0)
        ],
        axis=-1,
    )
    if not ok.any() or np.min(target) <= 0:
        raise ValueError("Empty frame or invalid reference")
    dist, idx = cKDTree(mid[ok]).query(target)
    result = dict(
        id=j,
        middle=i,
        supervised=len(ink),
        ink=int(ink.sum()),
        unique=int(len(np.unique(idx))),
        distance=np.percentile(dist, [50, 90, 99]).round(4).tolist(),
        scores={},
    )
    for name, response in answers.items():
        scores = response[ok][idx]
        n = int((scores >= 0).sum())
        result["scores"][name] = dict(
            supported=n,
            ap=float(average_precision_score(ink, scores)) if n else 0.0,
            auc=float(roc_auc_score(ink, scores)) if n else 0.0,
        )
    return result


def candidates(v, f, *, review_profiles=None, local_profiles=None):
    q, _ = seed(f)
    if not inside(q).any():
        return {}
    methods = baselines(f)
    methods["review"] = q
    methods["ridge"] = refine(f, q, v, profiles=review_profiles)[1]
    methods["local_ridge"] = refine(f, prune(methods["local"], f["Q"]), v, profiles=local_profiles)[
        1
    ]
    active = f["active"] & (f["span"] >= 8)
    methods["lower"] = grid(active, f["Q"][active], -1)
    methods["upper"] = grid(active, (f["Q"] + f["N"] * f["span"][..., None])[active], -1)
    return methods


def predict_site(v, f, meshes, net, site):
    chart = geometry(f, *site[-2:])
    scores = {}
    for name, q in meshes.items():
        layers, valid = render(v, chart, q, STEP if name.endswith("ridge") else 1)
        scores[name] = predict(net, layers, valid)
    return chart, scores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--mesh", type=Path, required=True)
    parser.add_argument("--ct", type=Path)
    parser.add_argument(
        "--winding", type=int, choices=(35, 39, 40, 41, 44), nargs="+", default=[35, 39, 40, 41, 44]
    )
    inputs(parser)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    import zarr

    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, ct=args.ct, m7=args.m7)
    net = load_reader(args.weights)
    for i in args.winding:
        f = measure(v, i - 1, i + 1, 1)[0]
        meshes = candidates(v, f)
        record = dict(
            middle=i,
            declined=not bool(meshes),
            digests={k: sha(q) for k, q in meshes.items()},
            regions=[],
        )
        w = f"w{i:03d}"
        source = PLAN["scans"][w]
        for site in SITES:
            j, index, y, x, _, _ = site
            if index != i or not meshes:
                continue
            chart, answers = predict_site(v, f, meshes, net, site)
            ref = read_xyz(args.mesh / source["mesh"])

            def plane(name):
                key = args.labels / source["labels"] / (w + "_" + name + ".zarr") / "0"
                return (
                    zarr.open_array(str(key), mode="r")[14, y - 160 : y + 160, x - 160 : x + 160]
                    > 0
                )

            valid = plane("supervision_mask")
            ink = plane("inklabels")[valid]
            result = evaluate_pixels(ref, valid, ink, site, chart, answers)
            record["regions"].append(result)
            print(j, result["scores"]["ridge"]["ap"], flush=True)
        (args.out / (w + ".json")).write_text(
            json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main()
