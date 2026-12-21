"""Count how much labelled foreign material a fixed review budget can locate.

Use the same pinned upstream checkout as relay_test. Only aggregate counts go to
stdout. Each input volume and all derived point coordinates stay local.
"""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import numpy as np
from . import relay_test as test, relay_spatial as rs, relay_check as check

DIGEST = "c704a353465e63eea7981a3a6c0b2690b0ea7cd9a90331b3a57d837b18800229"
METHODS = ("jump", "foreign", "review")


def sources():
    import scan_data

    test.sources()
    doc = scan_data.ROOT / "docs/surface-context-inputs.json"
    previous = json.loads(doc.read_bytes())["hashes"]
    names = sorted(
        (name, h)
        for name, h in {**scan_data.SURFACE_TEST, **previous}.items()
        if not name.startswith("10192_")
    )
    if (
        len(names) != 19
        or hashlib.sha256(json.dumps(names, sort_keys=True).encode()).hexdigest() != DIGEST
    ):
        raise ValueError("Check upstream region inventory")
    return names


def measure(raw, labels, sheet, rail):
    from surface_context import mesh_from_offsets
    from surface_benchmark import labels_at

    b, n, slab, tr = rs.inputs(raw, rail, 24)
    h0, p0 = rs.existing(slab, tr)
    base, normal, w_slab, w_tracks = rs.inputs(raw, rail, 64)
    wide, _ = rs.existing(w_slab, w_tracks)
    h, features, errors = check.capture(raw, base, normal, h0, p0)
    rank, location, priority, jump, foreign = check.maps(h, features, errors)
    mesh = mesh_from_offsets(raw, base, normal, h)
    valid = np.isfinite(mesh).all(axis=-1)
    proposed = [(float(jump.max()), jump), (float(foreign.max()), foreign), (rank, location)]
    candidates = [(v, check.peak(field, valid)) for v, field in proposed]
    # The entire prediction and all review priorities are fixed before scoring.
    short = test.support(labels, sheet, b, n, 24)
    good = test.support(labels, sheet, base, normal, 64)
    off = np.abs(np.arange(len(base)) - len(base) // 2)[:, None]
    outer = good & (off > 12)
    full = {}
    full["short"] = test.metrics(raw, labels, sheet, b, n, h0, short)
    for name, height in (("wide", wide), ("relay", h)):
        full[name] = test.metrics(raw, labels, sheet, base, normal, height, good)
        full[name + "_outer"] = test.metrics(raw, labels, sheet, base, normal, height, outer)
    sampled = labels_at(labels, mesh)
    other = good & (sampled > 0) & (sampled != sheet)
    target = good & (sampled == sheet)
    bad = np.argwhere(other)
    markers = []
    for score, ij in candidates:
        grid = np.linalg.norm(bad - ij, axis=1)
        spatial = np.linalg.norm(mesh[other] - mesh[ij], axis=1)
        markers.append(
            [
                score,
                int(other[ij]),
                int(np.any(grid <= 4)),
                int(np.any(grid <= 8)),
                int(np.any(spatial <= 8)),
            ]
        )
    no_anchor = np.broadcast_to(off > 0, good.shape)
    # Give all methods the same candidate vertices, including ones with no labels.
    row = np.stack(
        [a[no_anchor] for a in [jump, foreign, priority, good, other, target]], axis=1
    ).astype("f")
    if not np.isfinite(row).all():
        raise ValueError("Invalid priority")
    return full, markers, row


def region(raw, labels):
    from surface_benchmark import guides

    totals = {}
    marks = []
    arrays = []
    for sheet, rail in guides(labels):
        full, points, cells = measure(raw, labels, sheet, rail)
        for name, stats in full.items():
            dest = totals.setdefault(name, {})
            for k, v in stats.items():
                dest[k] = dest.get(k, 0) + v
        marks.append([full["relay"]["other"], *np.ravel(points).tolist()])
        arrays.append(cells)
    return dict(charts=len(marks), totals=totals), np.array(marks), np.concatenate(arrays)


def score(markers, cells):
    n = len(markers)
    t = int(np.rint(n * 0.2))
    hits = markers[:, 0].astype(int)
    touched = hits > 0
    ranking = {}
    for i, method in enumerate(METHODS):
        v = markers[:, 1 + 5 * i : 6 + 5 * i]
        order = np.argsort(-v[:, 0], kind="stable")
        top = order[:t]
        stats = touched[order]
        ap = (stats.cumsum() / np.arange(1, n + 1) * stats).sum() / max(1, stats.sum())
        a = dict(ap=float(ap), touch=int(touched[top].sum()), other=int(hits[top].sum()))
        for j, key in enumerate(["exact", "grid4", "grid8", "xyz8"], 1):
            a[key] = int(v[top, j].sum())
            a["all_" + key] = int(v[:, j].sum())
        ranking[method] = a
    position = {}
    for i, method in enumerate(METHODS):
        seq = np.argsort(-cells[:, i], kind="stable")
        position[method] = {}
        for pct in [1, 5, 10]:
            k = int(np.rint(len(seq) * pct / 100))
            labels = cells[seq[:k], 3:]
            counts = labels.sum(0, dtype="f8").astype(int)
            position[method][str(pct)] = dict(
                total=k, eligible=int(counts[0]), other=int(counts[1]), target=int(counts[2])
            )
    return dict(
        charts=n,
        reviewed=t,
        touched=int(touched.sum()),
        other=int(hits.sum()),
        unmarked=len(cells),
        ranking=ranking,
        positions=position,
    )


def main():
    import cv2
    import torch

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--region", type=int, choices=range(19))
    parser.add_argument("--offline", action="store_true")
    parser.add_argument(
        "--temporary",
        action="store_true",
        help="Fetch one region at a time into a temporary directory",
    )
    args = parser.parse_args()
    if args.offline and args.temporary:
        parser.error("--temporary needs online access")
    cv2.setNumThreads(1)
    torch.set_num_threads(1)
    all_marks = []
    all_cells = []
    for i, (name, hashes) in enumerate(sources()):
        if args.region is not None and i != args.region:
            continue
        if args.temporary:
            args.cache.mkdir(exist_ok=True, parents=True)
            with tempfile.TemporaryDirectory(dir=args.cache) as loose:
                raw, labels = test.read(Path(loose), name, hashes, False)
        else:
            raw, labels = test.read(args.cache, name, hashes, args.offline)
        summary, marks, cells = region(raw, labels)
        print(json.dumps(dict(region=name, **summary, review=score(marks, cells))), flush=True)
        all_marks.append(marks)
        all_cells.append(cells)
    print(json.dumps(score(np.concatenate(all_marks), np.concatenate(all_cells))))


if __name__ == "__main__":
    main()
