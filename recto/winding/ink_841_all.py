# SPDX-License-Identifier: MIT
"""Plan and evaluate the frozen 3D reader at every supervised PHerc. 841 vertex."""
import hashlib
from pathlib import Path
import numpy as np
from itertools import product
from scipy.spatial import cKDTree
import json, time, sys, tempfile

OFFSETS = np.arange(-13, 14)
COUNTS = (
    (60840, 13505, 30905, 7432, 12418),
    (37343, 12081, 18750, 6114, 7318),
    (48604, 11017, 10558, 2495, 21480),
)


def data(folder):
    with np.load(folder / "queries.npz", allow_pickle=False) as d:
        return d["p"], d["n"]


def probes(folder, records):
    tree = cKDTree(np.concatenate([a["p"][a["t"] > 0] for a in records]))
    arrays = {k: [] for k in ("r", "c", "y", "t", "surface", "dist")}
    for i, rec in enumerate(records):
        old = rec["t"] > 0
        y = rec["y"]
        rec["dist"] = tree.query(rec["p"])[0]
        if (
            len(y),
            int(y.sum()),
            int(old.sum()),
            int(y[old].sum()),
            int((rec["dist"] > 128).sum()),
        ) != COUNTS[i]:
            raise ValueError("Check mask and coordinate registration")
        rec["surface"] = np.full(len(y), i, "u1")
        for k in arrays:
            arrays[k].append(rec[k])
    p, n = (np.concatenate([a[k] for a in records]) for k in ("p", "n"))
    if len(p) != 146787 or not (np.isfinite(p).all() and np.isfinite(n).all()):
        raise ValueError("Check vertices")
    with (folder / "queries.npz").open("xb") as f:
        np.savez_compressed(f, p=p, n=n)
    with (folder / "labels.npz").open("xb") as f:
        np.savez_compressed(f, **{k: np.concatenate(v) for k, v in arrays.items()})
    return p, n


def prepare(cache, folder, online):
    from .ink_841 import targets, points

    folder.mkdir(exist_ok=True, parents=True)
    records = []
    for k in targets:
        p, n, y, t, r, c = points(cache / "benchmark841", k, online, include_other=True)
        records.append(dict(p=p, n=n, y=y, t=t, r=r, c=c))
    probes(folder, records)


def jobs(p, n):
    """Enumerate all stride-192 base corners intersecting the probe set."""
    lo, hi = np.floor((p.min(0) - 14 - 256) / 192).astype(int) + 1, np.floor(
        (p.max(0) + 14) / 192
    ).astype(int)

    def collect(ids, prefix):
        axis = len(prefix)
        if axis == 3:
            start = np.array(prefix, int)
            yield start, ids
            return
        x = p[ids, axis]
        for j in range(lo[axis], hi[axis] + 1):
            t = ids[(x >= 192 * j - 14) & (x < 192 * j + 256 + 14)]
            if t.size:
                yield from collect(t, prefix + [192 * j])

    for start, ids in collect(np.arange(len(p)), []):
        q, idx = local(p, n, start, ids)
        if len(q):
            yield start, ids


def local(p, n, start, ids):
    q = (p[ids, None] + n[ids, None] * OFFSETS[:, None]).astype("<f4")
    i, j = np.where(((q >= start) & (q < start + 256)).all(-1))
    return q[i, j].astype(float) - start, ids[i] * len(OFFSETS) + j


def key(q):
    return hashlib.sha256(q.astype("<f4").tobytes()).hexdigest()


def out(folder, start):
    return folder / ("cube-" + "-".join(map(str, start)) + ".npz")


def work(p, n, folder):
    return [(b, t) for b, t in jobs(p, n) if not out(folder, b).exists()]


def calculate(p, n, folder, vol, model, queue):
    from .ink_cube import InkCube
    from .ink_tiles import readcube

    for i, (base, use) in enumerate(queue):
        path = out(folder, base)
        if path.exists():
            continue
        q, _ = local(p, n, base, use)
        raw = readcube(vol, base)
        t = time.monotonic()
        cube = InkCube(raw, None, model)
        scores = np.concatenate([cube.at(q[k : k + 16384]) for k in range(0, len(q), 16384)])
        if not ((scores >= 0) & (scores <= 1)).all():
            raise ValueError("Check output")
        secs = time.monotonic() - t
        with tempfile.NamedTemporaryFile(dir=folder, delete=False) as f:
            np.savez_compressed(
                f,
                score=scores,
                ct=hashlib.sha256(raw.tobytes()).hexdigest(),
                query=key(q),
                seconds=secs,
                calls=cube.calls,
            )
        Path(f.name).replace(path)
        print(i + 1, len(queue), base.tolist(), len(q), cube.calls, round(secs, 2), flush=True)
        del cube, raw


def run(folder, cache, weights, online, limit):
    from .ink_panels import scan
    from .ribbon_read import load_model

    p, n = data(folder)
    queue = work(p, n, folder)
    if not queue:
        return
    apply = load_model(weights)
    vol = scan(cache, "PHerc0841", online)
    calculate(p, n, folder, vol, apply, queue[:limit])


def collect(folder):
    from .ink_tiles import tent

    p, n = data(folder)
    total = np.zeros(len(p) * len(OFFSETS))
    norm = np.zeros_like(total)
    stats = dict(seconds=0, calls=0, cubes=0, probes=len(total), visits=0)
    for base, use in jobs(p, n):
        q, idx = local(p, n, base, use)
        with np.load(out(folder, base), allow_pickle=False) as row:
            scores = row["score"]
            if (
                str(row["query"]) != key(q)
                or scores.shape != idx.shape
                or not ((scores >= 0) & (scores <= 1)).all()
            ):
                raise ValueError("Mismatched cache")
            w = tent(q)
            total[idx] += scores * w
            norm[idx] += w
            stats["seconds"] += row["seconds"].item()
            stats["calls"] += int(row["calls"])
            stats["cubes"] += 1
            stats["visits"] += len(idx)
    if np.any(norm <= 0):
        raise ValueError("Missing predicted support")
    return (total / norm).astype("f4").reshape(len(p), len(OFFSETS)), stats


def metrics(folder,fields):
    from sklearn.metrics import roc_auc_score, average_precision_score

    with np.load(folder / "labels.npz", allow_pickle=False) as rec:
        y, r, c, segment, distance = [rec[k] for k in ("y", "r", "c", "surface", "dist")]
        old = rec["t"] > 0
    output = {}
    for name, use in [
        ("far128", distance > 128),
        ("far256", distance > 256),
        ("other", ~old),
        ("old", old),
        ("all", np.ones_like(old)),
    ]:
        rows = []
        for i in range(3):
            idx = np.where(use & (segment == i))[0]
            rr, cc = r[idx], c[idx]
            table = np.full((max(rr) + 5, max(cc) + 5), -1, dtype="i4")
            table[rr, cc] = idx
            j = np.concatenate([table[rr + 4, cc], table[rr, cc + 4]])
            a = np.tile(idx, 2)
            keep = (j >= 0) & (y[a] != y[j])
            pos = np.where(y[a], a, j)[keep]
            neg = np.where(y[a], j, a)[keep]
            row = dict(n=len(idx), ink=int(y[idx].sum()), pairs=len(pos))
            for k, v in fields.items():
                gap = v[pos] - v[neg]
                row[k] = dict(
                    auc=float(roc_auc_score(y[idx], v[idx])),
                    ap=float(average_precision_score(y[idx], v[idx])),
                    local4=float(np.mean((gap > 0) + 0.5 * (gap == 0))) if len(gap) else None,
                    zeros=int((v[idx] == 0).sum()),
                )
            rows.append(row)
        means = {
            k: {
                g: float(np.mean([row[k][g] for row in rows]))
                for g in ("auc", "ap", "local4")
                if all(row[k][g] is not None for row in rows)
            }
            for k in fields
        }
        output[name] = dict(rows=rows, means=means)
    return output


def summary(folder):
    probs, resources = collect(folder)
    fields = dict(
        point=probs[:, 13],
        center=probs[:, 9:18].max(1),
        minus=probs[:, :9].max(1),
        plus=probs[:, 18:].max(1),
        mean4=probs[:, 9:18].mean(1),
        max2=probs[:, 11:16].max(1),
    )
    output = metrics(folder, fields)
    original = np.array([0.8703520820270474, 0.8820770158069798, 0.8192992707478706])
    diff = np.abs(original - [row["center"]["auc"] for row in output["old"]["rows"]])
    far = output["far128"]
    z = far["means"]["center"]["auc"]
    passed = (
        z >= 0.80
        and min(row["center"]["auc"] for row in far["rows"]) > 0.70
        and z > max(far["means"][k]["auc"] for k in ("minus", "plus"))
        and diff.max() < 0.001
    )
    return dict(
        transfer_pass=bool(passed),
        replay_max_difference=float(diff.max()),
        resources=resources,
        tests=output,
    )


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "infer", "score"))
    parser.add_argument("folder", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--weights", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if args.stage != "score" and args.cache is None:
        parser.error("Supply a source cache")
    if args.stage == "prepare":
        prepare(args.cache, args.folder, args.fetch)
    elif args.stage == "infer":
        if args.weights is None:
            parser.error("Supply Argus v3 weights")
        if args.limit is not None and args.limit < 1:
            parser.error("Specify a positive cube count")
        run(args.folder, args.cache, args.weights, args.fetch, args.limit)
    else:
        print(json.dumps(summary(args.folder), allow_nan=False))


if __name__ == "__main__":
    main()
