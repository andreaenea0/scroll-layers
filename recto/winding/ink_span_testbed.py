# SPDX-License-Identifier: MIT
"""Open a single continuous TIFXYZ over an entire panel and measure reached ink."""
import argparse
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from scipy import ndimage as ndi

from . import ink_first as base, ink_span as span, ink_reread
from .ink_panels import PANEL, record, scan
from .ink_tiles import readcube

NEW = ("span", "point", "plane")
PREVIOUS = base.NAMES + ("ridges",)
PITCH = {"PHerc0009B": 8.640, "PHerc0500P2": 9.362, "PHerc0841": 9.366}


def geometry(xyz, known, index, keep, owner, pitch):
    """Area of complete reference quads whose corners are all within tolerance."""
    take = np.zeros(known.shape, bool)
    ids = np.full(known.shape, -1, "i4")
    y, x = np.where(known)
    take[y[index], x[index]] = keep
    ids[y[index], x[index]] = owner
    quads = take[1:, 1:] & take[:-1, 1:] & take[1:, :-1] & take[:-1, :-1]
    labels, count = ndi.label(quads)
    if count:
        a, b = xyz[:-1, :-1][quads], xyz[1:, :-1][quads]
        c, d = xyz[1:, 1:][quads], xyz[:-1, 1:][quads]
        area = 0.5 * sum(np.linalg.norm(np.cross(i - a, c - a), axis=-1) for i in (b, d))
        mass = np.bincount(labels[quads], weights=area * (pitch / 1000) ** 2)
        total, largest = mass.sum(), mass.max()
    else:
        total = largest = 0
    boundary = joined = 0
    for axis in (0, 1):
        m, s = (np.swapaxes(v, 0, axis) for v in (ids, take))
        cross = (m[1:] >= 0) & (m[:-1] >= 0) & (m[1:] != m[:-1])
        boundary += int(cross.sum())
        joined += int((cross & s[1:] & s[:-1]).sum())
    return dict(
        area_mm2=float(total), largest_mm2=float(largest), components=int(count),
        crossing_pairs=boundary, both_reached=joined,
    )


def evaluate(row, index, owner, delta, prob, pitch):
    y = row["label"][row["known"]][index].astype(bool)
    if not ((prob >= 0) & (prob <= 1)).all() or not (delta >= 0).all():
        raise ValueError("Check geometry and readout")
    result = {}
    for dist in base.TOLERANCES:
        take = delta <= dist
        stats = geometry(row["xyz"], row["known"], index, take, owner, pitch)
        result[str(dist)] = dict(
            reached=int(take.sum()), positive=int(y[take].sum()), blank=int((~y[take]).sum()),
            ap_reached=base.ap_reached(y, prob, take), **stats,
        )
    return result


def cache_tiles(source, folder, name, cases, get):
    folder.mkdir(exist_ok=True, parents=True)
    records = []
    for i, origin, _, _ in cases:
        leaf = f"{name}-{i}.npz"
        dest = folder / leaf
        if not dest.is_file():
            with np.load(source / "fields" / leaf, allow_pickle=False) as rec:
                if not np.array_equal(origin, rec["origin"]):
                    raise ValueError("Tile origin mismatch")
                facts = span.tile(get(origin), rec["scores"], rec["seq"])
            with NamedTemporaryFile(dir=folder, delete=False) as f:
                np.savez_compressed(f, origin=origin, **facts)
            Path(f.name).replace(dest)
        with np.load(dest, allow_pickle=False) as saved:
            if not np.array_equal(origin, saved["origin"]):
                raise ValueError("Stale tile cache")
            records.append(dict(saved))
    return records


def previous(source, name, cases):
    control = {}
    for i, origin, index, _ in cases:
        with np.load(source / f"{name}-{i}.npz", allow_pickle=False) as r:
            if not np.array_equal(origin, r["origin"]) or not np.array_equal(index, r["index"]):
                raise ValueError("Check control geometry")
            for key in PREVIOUS:
                for col in ("prob", "delta"):
                    k = f"{key}_{col}"
                    control.setdefault(k, []).append(r[k])
    return {k: np.concatenate(v) for k, v in control.items()}


def panel(args, name):
    online = bool(args.fetch)
    cache = args.fetch or args.offline
    row = record(cache / "panels", name, online)
    cases = list(base.panel_cases(row))
    origins = np.stack([o for _, o, _, _ in cases])
    index = np.concatenate([ix for _, _, ix, _ in cases])
    owner = np.concatenate([np.full(len(ix), i) for i, _, ix, _ in cases])
    if len(np.unique(index)) != len(index):
        raise ValueError("Repeated cell")
    pitch = PITCH[name]
    data = scan(cache, name, online)

    def get(o):
        return readcube(data, o)

    features = cache_tiles(args.source, args.output / "tiles", name, cases, get)
    obj = span.Span(origins, features)
    # The automatic level and mesh use tile origins and predictor outputs only.
    slots = obj.modes()
    automatic = obj.mesh(slots[0]) if slots else None
    xyz = row["xyz"][row["known"]][index, ::-1].astype(float)
    q = xyz - obj.base
    # One simulated mark, chosen by spatial location, without using ink labels.
    mark = q[np.argmin(((q - q.mean(0)) ** 2).sum(1))]
    total_ink = int(row["label"][row["known"]][index].sum())
    control = previous(args.source, name, cases)
    scores = {
        key: evaluate(row, index, owner, control[key + "_delta"], control[key + "_prob"], pitch)
        for key in PREVIOUS
    }
    sizes = {}
    root = args.output / name
    root.mkdir(exist_ok=True)
    model = None
    for key in NEW:
        if key == "span":
            mesh = automatic
        else:
            mesh = obj.mesh(point=mark, flat=(key == "plane"))
        dest = root / (key + ".npz")
        if mesh is None or not np.isfinite(mesh).any():
            sizes[key] = dict(quads=0, components=0, area_voxels2=0, vertices=0)
            delta, score = np.full(len(q), np.inf), np.zeros(len(q))
        else:
            sizes[key] = span.describe(mesh)
            if not dest.is_file():
                if model is None:
                    model = ink_reread.v4(args.v4, online, args.threads)
                block, ok = obj.cut(mesh, get)
                prob = span.read(block, ok, model)
                delta, score = base.measure(obj, mesh, prob, ok, q)
                with NamedTemporaryFile(dir=root, delete=False) as f:
                    np.savez_compressed(f, delta=delta, score=score, origin=obj.base,
                                        mesh=mesh, index=index, prob=prob, ok=ok)
                Path(f.name).replace(dest)
            with np.load(dest, allow_pickle=False) as rec:
                if (not np.array_equal(rec["index"], index)
                        or not np.array_equal(rec["origin"], obj.base)
                        or not np.array_equal(rec["mesh"], mesh, equal_nan=True)):
                    raise ValueError("Start a fresh comparison directory")
                delta, score = rec["delta"], rec["score"]
            if args.export and not (root / f"{key}.tifxyz").exists():
                span.export(root / f"{key}.tifxyz", mesh, obj.base, PANEL[name][0][:14])
        scores[key] = evaluate(row, index, owner, delta, score, pitch)

    result = dict(panel=name, cells=len(q), ink=total_ink, tiles=len(cases), meshes=sizes, methods=scores)
    (root / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(name, json.dumps({k: v["4"] for k, v in scores.items()}, allow_nan=False))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="ink_first crops-ridges folder including fields")
    p.add_argument("output", type=Path)
    p.add_argument("--v4", type=Path, required=True)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", type=Path)
    source.add_argument("--offline", type=Path)
    p.add_argument("--export", action="store_true", help="Also write each local TIFXYZ")
    p.add_argument("--only", choices=tuple(PANEL), nargs="+")
    p.add_argument("--threads", type=int, default=2)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for name in args.only or PANEL:
        panel(args, name)


if __name__ == "__main__":
    main()
