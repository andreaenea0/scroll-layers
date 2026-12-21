"""Make one-point tests from existing Vesuvius annotations, before generating predictions."""

import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

from recto.stack.atlas_eval import Collector

from .disk import grid, predict
from .front import build


def select(file):
    rows = pq.read_table(
        file,
        columns=[
            "scroll",
            "volume",
            "category",
            "canvas",
            "label",
            "scribble_id",
            "points_zyx",
            "normals_zyx",
        ],
    ).to_pylist()
    names = {(r["scroll"], r["volume"], r["canvas"]) for r in rows}
    if len(names) != 1:
        raise ValueError("Expected a single canvas")
    scroll, volume, _ = names.pop()
    bands = {}
    negative = []
    for row in rows:
        x = np.asarray(row["points_zyx"], dtype="f8")[:, ::-1]
        if row["label"] == "no_ink":
            negative.append(x)
        elif row["label"] == "ink":
            normals = np.asarray(row["normals_zyx"], dtype="f8")[:, ::-1]
            if normals.shape != x.shape:
                raise ValueError("Check normals")
            bands.setdefault(row["scribble_id"], []).append(np.column_stack((x, normals)))
    if not negative:
        return
    control = np.unique(np.concatenate(negative), axis=0)
    for k in sorted(bands):
        points = np.concatenate(bands[k])
        p, ids = np.unique(points[:, :3], axis=0, return_index=True)
        n = points[ids, 3:]
        norm = np.linalg.norm(n, axis=1)
        if not (np.isfinite(p).all() and np.isfinite(n).all() and np.all(norm > 0.5)):
            raise ValueError("Check annotation coordinates")
        n = n / norm[:, None]
        # Center on the actual point nearest the componentwise median, using no estimator.
        mid = p[np.linalg.norm(p - np.median(p, axis=0), axis=1).argmin()]
        radius = np.linalg.norm(control - mid, axis=1)
        choice = int(np.abs(radius - 80.0).argmin())
        seed = control[choice]
        dist = np.linalg.norm(p - seed, axis=1)
        test = (dist >= 24.0) & (dist <= 112.0)
        yield dict(
            scroll=scroll,
            volume=volume,
            seed=seed,
            points=p[test],
            normals=n[test],
            radius=float(radius[choice]),
            all_points=len(p),
        )


SOURCE = "https://huggingface.co/datasets/Dreamskid/herculabels/resolve/fe75de93b3303a15131738fb576b54fee0a64c69/"
FILES = [
    [
        "3d/9.36um/PHerc0500P2/organisers_fine_pherc0500p2_validation/20250825181859-2.215um-20260918-validation.parquet",
        1755130,
        "d364e6d0d3976ac2b86d1fbf2f021ccbdbfc16d955c56a538ef8bf4a94ff491b",
    ],
    [
        "3d/9.36um/PHerc0841/organisers_fine_pherc0841_validation/20260220213127-2.403um-20260918-validation.parquet",
        1008760,
        "eba557a1f727767231a404c77d7751d660a9d542252490317cf389d503082725",
    ],
    [
        "3d/9.36um/PHerc0841/organisers_fine_pherc0841_validation/20260220214732-2.403um-20260918-validation.parquet",
        513822,
        "2a66a2bc77ead6fb5d207632582d72a2b4cd11f13eb0b281e623d6ad7d191999",
    ],
    [
        "3d/9.36um/PHerc0841/organisers_fine_pherc0841_validation/20260221022814-2.403um-20260918-validation.parquet",
        808311,
        "8524032f4cd3c7762d459ee6c6831b723eb20d890ae9a298233eae9c4661f18c",
    ],
    [
        "3d/9.36um/PHerc0814/organisers_fine_pherc0814_validation/20260226000000-2.399um-20260918-validation.parquet",
        79562,
        "9503118c87a7e15ff1e3c1836d891eadfca0ecd980ca3ae4c744823f2eb3cce3",
    ],
    [
        "3d/9.36um/PHerc0139/organisers_fine_pherc0139_validation/20260126000000-2.399um-20260918-validation.parquet",
        41129,
        "3f3c61efc3133ff8f0edbb32937925f9e13e60a963ebba4e14c75c5c85ab2b0f",
    ],
    [
        "3d/8.64um/PHerc1447/nader_pherc1447_w058/nader-w058.parquet",
        2025277,
        "8b75dfad91a6c126880ee8b33845e76d2d49ba58b3e75c516f1d57c7e5fbd1cd",
    ],
    [
        "3d/8.64um/PHerc1447/nader_pherc1447_w060/nader-w060.parquet",
        1626815,
        "f312a2ad4fdaac1347ac27bbd87da2c3607fb78356c3a1e8567d1341da3c4ba9",
    ],
]
SHAPES = [(19, 2883), (15, 897), (9, 777), (12, 766), (5, 251), (2, 126), (24, 1345), (18, 1000)]


def data(root, i):
    key, size, digest = FILES[i]
    file = root / f"{i}.parquet"
    if not file.exists():
        root.mkdir(exist_ok=True, parents=True)
        with urllib.request.urlopen(SOURCE + key, timeout=90) as stream:
            raw = stream.read(size + 1)
        if len(raw) != size or hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError("Check annotation download")
        file.write_bytes(raw)
    if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
        raise ValueError("Check annotations")
    rows = list(select(file))
    if (len(rows), sum(len(c["points"]) for c in rows)) != SHAPES[i]:
        raise ValueError("Check seed positions")
    return rows


def origin_key(site):
    return (
        site["scroll"]
        + "/representations/predictions/surfaces/"
        + site["volume"]
        + "-surface-20260413222639-surface-m7-L0-th0.2.zarr/0"
    )


def distances(t, g, size):
    h = t.read(g)
    h = h[abs(h["cosine"]) >= 0.6]
    u = h["ray"]
    e = abs(h["depth"] - 24)
    dist = np.full(size, np.inf)
    np.minimum.at(dist, u, e)
    return dist


def measure(meshes, site):
    p = site["points"]
    n = site["normals"]
    t = Collector(p - 24 * n, n, np.full(len(p), 48.0), output=True)
    try:
        errors = [distances(t, g, len(p)) for g in meshes]
    finally:
        t.close()
    common = np.isfinite(errors[0]) & np.isfinite(errors[1])
    counts = []
    for e in errors:
        counts.append(
            dict(
                hits=[int((e <= k).sum()) for k in (1, 2, 4, 8)],
                total=int(np.isfinite(e).sum()),
                over8=int(((e > 8) & np.isfinite(e)).sum()),
                within2_common=int((common & (e <= 2)).sum()),
            )
        )
    return dict(n=len(p), common=int(common.sum()), seed_surface=counts[0], disk=counts[1])


def pair(peer, site):
    key = origin_key(site)
    seed = site["seed"]
    block, origin = peer.box(key, seed - 150, seed + 150)
    axes, uv, heights, support = peer.trace(block, seed - origin)
    other = peer.xyz_map(seed, axes, uv, heights["fused"])
    other = np.where(support[..., None], other, -1.0).astype("<f4")
    _, z, mask, _, _ = predict(block, seed - origin, axes)
    ours = grid(seed, axes, z, mask)
    return other, ours


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--labels", type=Path, required=True)
    parser.add_argument("--build", action="store_true")
    parser.add_argument(
        "--list", action="store_true", help="Verify selection without fitting a surface"
    )
    args = parser.parse_args()
    if args.build:
        build()
    if not args.list:
        import ridge

        ridge.CACHE = args.cache
        args.out.mkdir(parents=True)
    for i in range(len(FILES)):
        sites = data(args.labels, i)
        print(i, sites[0]["scroll"], SHAPES[i], flush=True)
        if args.list:
            continue
        for j, site in enumerate(sites):
            meshes = pair(ridge, site)
            entry = dict(canvas=i, stroke=j, scroll=site["scroll"], **measure(meshes, site))
            (args.out / f"{i}-{j:02d}.json").write_text(
                json.dumps(entry, indent=2, allow_nan=False) + "\n"
            )
            print(json.dumps(entry), flush=True)


if __name__ == "__main__":
    main()
