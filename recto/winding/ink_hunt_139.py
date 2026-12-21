"""Evaluate a raw-CT sheet shortlist on the public CubeInk PHerc. 139 contexts."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from sklearn.metrics import average_precision_score, roc_auc_score

from .ink_cube import InkCube
from .ink_hunt import sample
from .ink_hunt_test import methods, measure
from .ink_trace_test import distances

MANIFESTS = {
    "frozen.json": "dc9c016ef103f681b0b5103301043fdc627e2ba8fe259243bf6f55cb2b7a4015",
    "layers.json": "b37a51c705750b8987107346fdf797d29a9d83a7a6dd77950f5a19dfa3aa7c17",
}


def check(value, expected):
    if hashlib.sha256(value).hexdigest() != expected:
        raise ValueError("Check upstream arrays against the frozen manifest")


def manifests(path):
    out = []
    for f, h in MANIFESTS.items():
        data = (path / f).read_bytes()
        check(data, h)
        out.append(json.loads(data))
    return out


def predict(raw, reader):
    """No references or normal hints. Return geometry and native score field."""
    field = InkCube(raw, None, reader)
    scores, seq = sample(field)
    grids = dict(methods(field.leaves, scores, seq))
    return field.leaves, grids, field.dense()


def shifted(volume, p, n, extent=4):
    return np.stack(
        [
            ndi.map_coordinates(volume, p + j * n, order=1, output=np.float32)
            for j in range(-extent, extent + 1)
        ]
    )


def fresh(prediction, data):
    chart, grids, dense = prediction
    mask = data["valid"]
    y = data["label"][mask] > 0
    q = data["coords"][:, mask]
    normal = data["normal"][:, mask]
    rows = {name: measure(chart, meshes, q.T, y) for name, meshes in grids.items()}
    offsets = shifted(dense, q, normal, 12)
    band = offsets[8:17].max(0)
    center = ndi.map_coordinates(chart.cube, q - 0.5 * normal, order=1, output=np.float32)

    def auc(scores):
        return float(roc_auc_score(y, scores))

    ink = dict(
        max4=auc(band),
        center=auc(offsets[12]),
        avg3=auc(offsets[9:16].mean(0)),
        ap=float(average_precision_score(y, band)),
        off12=auc((offsets[0] + offsets[-1]) / 2),
        ct=auc(center),
    )
    return dict(geometry=rows, ink=ink)


def first_rank(chart, meshes, q):
    out = np.full(len(q), 4)
    for i, mesh in enumerate(meshes, 1):
        reach = distances(chart, mesh, q) <= 4
        out[reach] = np.minimum(out[reach], i)
    return out


def pairs(prediction, data):
    chart, grids, dense = prediction
    p, q = data["p"], data["q"]
    y = data["y"].astype(bool)
    if not y.all():
        raise ValueError("Check endpoint direction")
    rows = {}
    for name, meshes in grids.items():
        a, b = first_rank(chart, meshes, p.T), first_rank(chart, meshes, q.T)
        tab = np.zeros((4, 4), int)
        np.add.at(tab, (a - 1, b - 1), 1)
        rows[name] = dict(
            first=int((a < b).sum()),
            second=int((b < a).sum()),
            tied=int(((a == b) & (a < 4)).sum()),
            neither=int(((a == 4) & (b == 4)).sum()),
            ranks=tab.tolist(),
        )
    left = shifted(dense, p, data["n"])
    right = shifted(dense, q, data["b"])
    responses = {}
    for name, t in [
        ("max4", lambda z: z.max(0)),
        ("center", lambda z: z[4]),
        ("mean3", lambda z: z[1:-1].mean(0)),
    ]:
        gap = t(left) - t(right)
        responses[name] = dict(
            wins=int((gap > 0).sum()), ties=int((gap == 0).sum()), margin=float(gap.mean())
        )
    return dict(n=len(y), geometry=rows, ink=responses)


def assess(data, tag, meta, pred, paired):
    for k, h in meta["hashes"].items():
        if k != "cube":
            check(data[k].tobytes(), h)
    if paired:
        report = pairs(pred, data)
        if report["n"] != meta["n"]:
            raise ValueError(tag)
    else:
        report = fresh(pred, data)
        first = report["geometry"]["vote"]
        if first["n"] != meta["n"] or first["ink"] != meta["ink"]:
            raise ValueError(tag)
    return dict(tile=tag, **report)


def run(path, net):
    for (folder, paired), index in zip(
        [("fresh", False), ("layers", True)], manifests(path), strict=True
    ):
        last = None
        pred = None
        for tag, meta in sorted(index.items(), key=lambda item: item[1]["origin"]):
            with np.load(path / folder / (tag + ".npz"), allow_pickle=False) as data:
                raw = data["cube"]
                digest = meta["hashes"]["cube"]
                check(raw.tobytes(), digest)
                if digest != last:
                    pred = None
                    pred = predict(raw, net)
                    last = digest
                yield assess(data, tag, meta, pred, paired)


def main():
    from .ink_argus import reader

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "upstream",
        type=Path,
        help="CubeInk root with original manifests and generated fresh and layers arrays",
    )
    p.add_argument("--weights", type=Path, required=True)
    p.add_argument("--fetch-weights", action="store_true")
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    net = reader(a.weights, fetch=a.fetch_weights, threads=a.threads)
    for result in run(a.upstream, net):
        print(json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
