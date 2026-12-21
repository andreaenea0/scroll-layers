"""Measure unlabeled exported PHerc. 1447 surfaces on public reference normals."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from recto.stack.atlas_eval import Collector, patches
from recto.stack.input import Scan
from recto.stack.refit import Crop, adjust

from .data import read_xyz, sha
from .fan import CT, HIGH, LOW, SHAPE
from .solver import faces, frame, incident, inside


def references(v, atlas):
    for i in [58, 60, 62]:
        yield f"w{i:03d}", v.grid(i)[0]
    for part, index, meta, q in patches(atlas, v, v.online):
        if not meta["scan"].endswith(v.keys["raw"] + "/0"):
            raise ValueError("Check reference frame")
        yield f"atlas-{part}-{index}", q


def prepare(v, atlas):
    targets = {}
    for name, q in references(v, atlas):
        active = inside(q) & ((q >= np.array(LOW) + 8) & (q < np.array(HIGH) - 8)).all(-1)
        if not active.any():
            continue
        n = frame(q, inside(q), 0.68)
        keep = active & incident(faces(q)) & (np.linalg.norm(n, axis=-1) > 0.99)
        if keep.any():
            targets[name] = (q[keep].astype(float), n[keep])
    if len(targets) != 19:
        raise ValueError("Check three registered and sixteen ATLAS targets")
    return targets


def counts(d, low, high):
    return dict(
        n=len(d),
        within1=int((d <= 1).sum()),
        within2=int((d <= 2).sum()),
        within4=int((d <= 4).sum()),
        within8=int((d <= 8).sum()),
        multiple4=int((high - low > 0.05).sum()),
    )


def assess(targets, meshes, registered=3):
    ids = list(targets)
    ends = np.cumsum([len(targets[k][0]) for k in ids])
    groups = [slice(i, j) for i, j in zip([0, *ends[:-1]], ends)]
    p = np.vstack([targets[k][0] for k in ids])
    n = np.vstack([targets[k][1] for k in ids])
    ctx = Collector(p - 8 * n, n, np.full(len(p), 16.0), output=True)
    dist = np.full(len(p), np.inf)
    low = dist.copy()
    high = -dist
    scores = {}
    try:
        for name, q in meshes:
            if name in scores:
                raise ValueError("Repeated export name")
            hits = ctx.read(q)
            hits = hits[np.abs(hits["cosine"]) >= 0.6]
            rays = hits["ray"]
            delta = hits["depth"] - 8
            np.minimum.at(dist, rays, np.abs(delta))
            close = np.abs(delta) <= 4
            np.minimum.at(low, rays[close], delta[close])
            np.maximum.at(high, rays[close], delta[close])
            line = dict(sha256=sha(q))
            for limit in [2, 4]:
                distinct = np.unique(rays[np.abs(delta) <= limit])
                pos = np.searchsorted(distinct, ends)
                line[f"within{limit}"] = np.diff(pos, prepend=0).tolist()
            scores[name] = line
    finally:
        ctx.close()
    if not scores:
        raise ValueError("No candidate meshes")
    per = {}
    for index, (key, g) in enumerate(zip(ids, groups)):
        r = counts(dist[g], low[g], high[g])
        for limit in [2, 4]:
            best = max(scores, key=lambda a: scores[a][f"within{limit}"][index])
            r[f"single{limit}"] = scores[best][f"within{limit}"][index]
            r[f"best{limit}"] = best
        per[key] = r
    result = {}
    for label, selected in [("registered", ids[:registered]), ("atlas", ids[registered:])]:
        fields = ["within1", "within2", "within4", "within8", "multiple4", "single2", "single4"]
        pooled = {k: sum(per[j][k] for j in selected) for k in ["n", *fields]}
        macro = {k: sum(per[j][k] / per[j]["n"] for j in selected) / len(selected) for k in fields}
        result[label] = dict(pooled=pooled, mean=macro)
    return dict(summary=result, targets=per, components=scores)


def exported(root, ct=None):
    files = sorted(root.glob("*/x.tif"))
    if len(files) != 80:
        raise ValueError("Expected 80 TIFXYZ outputs")
    for f in files:
        q = read_xyz(f.parent).astype("f4")
        q[~inside(q)] = -1
        if not faces(q).any():
            raise ValueError(f.name)
        if ct is not None:
            v = inside(q)
            normal = frame(q, v, 0.68)[v, :2]
            points = q[v]
            center = (
                np.column_stack(
                    [np.full(len(points), 1120), 1180 - 840 * (points[:, 2] - LOW[2]) / 1535]
                )
                + LOW[:2]
            )
            dot = (normal * (points[:, :2] - center)).sum(1)
            q, _ = adjust(ct, q, flip=bool(np.median(dot) < 0))
        yield f.parent.name, q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "meshes", type=Path, help="Directory containing exactly 80 segment directories"
    )
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument(
        "--refit", type=Path, help="Apply the secondary CT correction using this raw NPY crop"
    )
    args = parser.parse_args()
    ct = None
    if args.refit:
        raw = np.load(args.refit, mmap_mode="r", allow_pickle=False)
        if raw.shape != SHAPE or hashlib.sha256(raw).hexdigest() != CT:
            raise ValueError("Check raw crop")
        ct = Crop(raw, np.array(LOW))
    if args.out.exists():
        parser.error("Use a new report")
    v = Scan(1447, args.fetch, online=True)
    result = assess(prepare(v, args.atlas), exported(args.meshes, ct))
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
