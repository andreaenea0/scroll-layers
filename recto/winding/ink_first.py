# SPDX-License-Identifier: MIT
"""Credit a predicted ink response only on the proposed surface being opened."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from scipy import ndimage as ndi

from . import ink_reread
from .ink_cube import InkCube
from .ink_hunt import mark, modes, observations, sample, weights
from .ink_panels import PANEL, record, scan
from .ink_tiles import blocks, readcube
from .ink_trace import anchored, coarse

NAMES = ("center", "peak", "weighted", "vote", "reader_support", "agreement")
TOLERANCES = (2, 4, 8)


def panel_cases(row):
    """Select non-overlapping 192³ interiors using only the coverage mask."""
    q = row["xyz"][row["known"]][:, ::-1].astype(float)
    for i, (start, idx) in enumerate(blocks(q)):
        local = q[idx] - start
        ok = np.abs(local - 127.5).max(1) < 96
        if ok.sum() >= 1024:
            yield i, start, idx[ok], local[ok]


def proposals(chart, scores, seq):
    """Compare the original first choices. Keep all three votes for reordering."""
    wide = coarse(chart)
    p, s, d = observations(chart, wide, scores, seq)
    center = np.full(3, 127.5)
    yield "center", center, anchored(wide, center)
    if not len(d):
        return
    for name, value in [("peak", s), ("weighted", weights(p, s))]:
        seed = mark(wide, d[np.argmax(value)], p, s, d)
        yield name, seed, anchored(wide, seed)
    for level in modes(p, s, d):
        seed = mark(wide, level, p, s, d)
        yield "vote", seed, anchored(wide, seed)


def measure(chart, mesh, prob, valid, points):
    """Sample an exported triangular grid and its reread at corresponding locations."""
    rc = (points - chart.center) @ chart.ax[:2].T + chart.shift
    ij = np.floor(rc / 2).astype(int)
    i = np.clip(ij[:, 0], 0, mesh.shape[0] - 2)
    j = np.clip(ij[:, 1], 0, mesh.shape[1] - 2)
    u, v = (rc / 2 - np.stack((i, j), axis=-1)).T[..., None]
    a, b = mesh[i, j], mesh[i + 1, j]
    d, e = mesh[i + 1, j + 1], mesh[i, j + 1]
    p = ((1 - np.maximum(u, v)) * a + np.maximum(u - v, 0) * b
         + np.minimum(u, v) * d + np.maximum(v - u, 0) * e)
    delta = np.linalg.norm(points - p, axis=1)
    score = ndi.map_coordinates(prob, rc.T, order=1, mode="constant")
    support = ndi.map_coordinates(valid.astype(float), rc.T, order=1, mode="constant")
    delta[(support < 1 - 1e-8) | ~np.isfinite(delta)] = np.inf
    return delta, score


def score_one(field, scores, seq, model, base, points, *, ridges=False):
    """Use native float32 XYZ quantization before rendering every candidate."""
    chart = field.leaves
    predicted = {}
    votes = []
    for name, seed, grid in proposals(chart, scores, seq):
        mesh = ink_reread.local_grid(grid, base)
        a, ok, info = ink_reread.assess(field, mesh, model)
        if name == "vote":
            votes.append((len(votes) + 1, seed, mesh, a, ok, info))
        else:
            predicted[name] = (1, seed, mesh, a, ok, info)
    for rule in NAMES[3:]:
        if votes:
            predicted[rule] = ink_reread.order(votes, rule)[0]
    names = NAMES
    if ridges:
        from .ink_ridges import first

        names = NAMES + ("ridges",)
        pick = first(chart, scores, seq)
        if pick is not None:
            seed, grid = pick
            mesh = ink_reread.local_grid(grid, base)
            a, ok = ink_reread.reread(chart.cube, mesh, model)
            predicted["ridges"] = (1, seed, mesh, a, ok, {})
    # No evaluation point enters the chart, rendering, model or ranking above.
    records = {}
    for name in names:
        if name in predicted:
            rank, _, mesh, a, ok, _ = predicted[name]
            delta, score = measure(chart, mesh, a, ok, points)
        else:
            rank, delta, score = 0, np.full(len(points), np.inf), np.zeros(len(points))
        records[name + "_rank"] = rank
        records[name + "_delta"] = delta
        records[name + "_prob"] = score
    return records


def ap_reached(y, p, keep):
    """Average precision among reached points times the fraction of all ink reached."""
    if not y.any():
        return None
    if not keep.any():
        return 0.0
    _, groups, size = np.unique(-p[keep], return_inverse=True, return_counts=True)
    positives = np.bincount(groups[y[keep]], minlength=len(size))
    precision = positives.cumsum() / size.cumsum()
    return float((precision * positives).sum() / y.sum())


def results(parts, label, names=NAMES):
    indices = np.concatenate([r["index"] for r in parts])
    if len(np.unique(indices)) != len(indices):
        raise ValueError("Repeated reference position")
    y = label[indices].astype(bool)
    report = dict(crops=len(parts), cells=len(y), ink=int(y.sum()), methods={})
    for name in names:
        p = np.concatenate([r[name + "_prob"] for r in parts])
        delta = np.concatenate([r[name + "_delta"] for r in parts])
        if not ((p >= 0) & (p <= 1)).all():
            raise ValueError("Nonfinite or invalid scores")
        rows = {}
        for r in TOLERANCES:
            keep = delta <= r
            rows[str(r)] = dict(
                reached=int(keep.sum()),
                positive=int(y[keep].sum()),
                blank=int((~y[keep]).sum()),
                ap_reached=ap_reached(y, p, keep),
            )
        report["methods"][name] = rows
    return report


def run(args):
    from .ink_argus import reader

    names = NAMES + ("ridges",) if args.ridges else NAMES
    suffix = "-ridges" if args.ridges else ""
    folder = args.out / ("crops" + suffix + ("-fp32" if args.fp32 else ""))
    folder.mkdir(exist_ok=True, parents=True)
    cache = args.fetch or args.offline
    fetch = bool(args.fetch)
    argus = check = None
    remaining = args.limit
    reports = {}
    for name in args.only or PANEL:
        row = record(cache / "panels", name, fetch)
        volume = None
        parts = []
        chosen = []
        for i, base, index, q in panel_cases(row):
            dest = folder / f"{name}-{i}.npz"
            digest = hashlib.sha256(q.astype("<f8").tobytes()).hexdigest()
            if not dest.is_file():
                if remaining == 0:
                    print("Partial run, resume with the same output folder")
                    return
                if volume is None:
                    volume = scan(cache, name, fetch)
                if argus is None:
                    argus = reader(args.weights, fetch=fetch, threads=args.threads, fp32=args.fp32)
                    check = ink_reread.v4(args.v4, fetch, args.threads)
                field = InkCube(readcube(volume, base), None, argus)
                scores, seq = sample(field)
                values = score_one(field, scores, seq, check, base, q, ridges=args.ridges)
                if args.save_scores:
                    # Optional CT-only intermediate for further experiments.
                    aux = folder / "fields"
                    aux.mkdir(exist_ok=True)
                    with NamedTemporaryFile(dir=aux, delete=False) as f:
                        np.savez_compressed(f, scores=scores, seq=seq, origin=base)
                    Path(f.name).replace(aux / dest.name)
                with NamedTemporaryFile(dir=folder, delete=False) as f:
                    np.savez(f, **values, index=index, digest=digest, origin=base)
                Path(f.name).replace(dest)
                del field
                print("saved", name, i, flush=True)
                if remaining is not None:
                    remaining -= 1
            with np.load(dest, allow_pickle=False) as rec:
                if (not np.array_equal(rec["index"], index) or str(rec["digest"]) != digest
                        or not np.array_equal(rec["origin"], base)):
                    raise ValueError(f"{dest} differs from query plan")
                parts.append(dict(rec))
            chosen.append(i)
        label = row["label"][row["known"]]
        summary = results(parts, label, names)
        summary["candidates"] = [
            dict(tile=i, reader_rank=int(r["reader_support_rank"]),
                 agreement_rank=int(r["agreement_rank"]), **results([r], label, names))
            for i, r in zip(chosen, parts, strict=True)
        ]
        if args.ridges:
            for tile, rec in zip(summary["candidates"], parts, strict=True):
                tile["ridge_proposal"] = bool(rec["ridges_rank"])
        reports[name] = summary
        (args.out / f"{name}{suffix}.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
        print(name, summary["cells"], summary["ink"], flush=True)
    if set(reports) == set(PANEL):
        means = {
            k: {str(t): float(np.mean([r["methods"][k][str(t)]["ap_reached"]
                                        for r in reports.values()]))
                for t in TOLERANCES}
            for k in names
        }
        print(json.dumps(means, indent=2, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", type=Path)
    source.add_argument("--offline", type=Path)
    parser.add_argument("--only", choices=tuple(PANEL), nargs="+")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--weights", type=Path, required=True, help="Argus v3")
    parser.add_argument("--v4", type=Path, required=True, help="Reader V4")
    parser.add_argument("--fp32", action="store_true", help="Use float32 on CPUs without fast bfloat16")
    parser.add_argument("--ridges", action="store_true", help="Also test single-surface ridge consensus")
    parser.add_argument("--save-scores", action="store_true", help="Keep local score lattices for new crops")
    args = parser.parse_args()
    if args.threads < 1 or (args.limit is not None and args.limit < 0):
        parser.error("Choose positive threads and a nonnegative limit")
    run(args)


if __name__ == "__main__":
    main()
