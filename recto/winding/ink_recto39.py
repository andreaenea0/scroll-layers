# SPDX-License-Identifier: MIT
"""Run the pinned Recto test with the axis-free Ink Cube predictor on CPU."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean
import sys
from tempfile import NamedTemporaryFile
import time

import numpy as np

from .ink_cube import InkCube
from .ink_reader_v3 import reader, DIGEST

RECTO = {
    "evaluate.py": "ea1ba8792463e0d144112465b8a64d2f7312412c9e3a78f18b03331becf3e910",
    "report.py": "a823244e3aadf2bd51bf5d52cf028b2a1e42f3850442f435a9381d3c8bcbdd48",
    "benchmark/rebuild.py": "782f0089230b0291ee194721b9e8256ad5bede74daf27b9b1b7a6c0f85488fbb",
    "atlas.py": "07a0d427edfe380eaf693546f00ff2db5f3a854998c2d8451bca8d3507010770",
    "results.csv": "e51ee3298899503649b109787bf798a9631fe75836e4cd92f9539c49c6027df3",
}
GROUPS = ("B1", "C0", "H0")
CLOSE = {"H0_22_07_06", "H0_22_07_07"}
METRICS = (
    "core_auc", "auc", "core_center_auc", "core_mean_auc",
    "core_low_offset_auc", "core_high_offset_auc", "local",
)


def reference(root):
    """Use a separate trusted checkout of Kapersky1337/recto-3d at d81c5bb."""
    root = root.resolve()
    for path, digest in RECTO.items():
        if hashlib.sha256((root / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Check Recto revision or line endings in {path}")
    sys.path.insert(0, str(root))
    import evaluate
    import report

    if Path(evaluate.__file__).resolve().parent != root or Path(report.__file__).resolve().parent != root:
        raise ImportError("Unexpected scorer location")
    with (root / "results.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    results = {r["id"]: {k: (float(v) if v else None)
                         for k, v in r.items() if k != "id"} for r in rows}
    keys = list(evaluate.interleave(GROUPS))
    if len(keys) != 39 or set(keys) != results.keys():
        raise ValueError("Check Recto test set")
    return evaluate, report, results, keys


def predict(raw, model, *, face=False):
    if raw.shape != (256,)*3 or raw.dtype != np.uint8:
        raise ValueError("Use the native 256 cube")
    t0 = time.perf_counter()
    field = InkCube(raw, None, model, face=face)
    a = field.dense()
    if not np.isfinite(a).all():
        raise ValueError("Non-finite volume")
    stored = np.rint(a * 255).clip(0, 255).astype("u1")
    stored.setflags(write=False)
    return stored, dict(wall_s=time.perf_counter()-t0, reader_s=field.model_seconds,
                        calls=field.calls, reader=DIGEST, face=face,
                        raw_sha256=hashlib.sha256(raw).hexdigest(),
                        byte_sha256=hashlib.sha256(stored).hexdigest())


def measure(name, data, stored, work, evaluation):
    """Only now access the reference coordinates and labels."""
    scorer, report, baselines, _ = evaluation
    if stored.shape != (256,)*3 or stored.dtype != np.uint8:
        raise ValueError("Expected uint8 volume")
    if (work["raw_sha256"], scorer.label_identity(data)) != scorer.SAMPLES[name]:
        raise ValueError(f"Check inputs for {name}")
    field = stored.astype(np.float32) / 255
    row = scorer.measure(data, field)
    core = np.minimum(data["zyx"], 255-data["zyx"]).min(1) >= 32
    p, n = data["zyx"][core], data["normal"][core]
    left, right = report.pairs(data["uv"][core], data["ink"][core])
    peak = np.maximum.reduce([report.sample(field, p + h*n) for h in range(-4, 5)])
    row.update(pairs=len(left), local=report.win_rate(peak, left, right))
    for k in ("n", "positive", "interior", "interior_positive", "pairs"):
        if row[k] != baselines[name][k]:
            raise ValueError(f"Counts differ for {name} on {k}")
    for k in METRICS:
        if (row[k] is None) != (baselines[name][k] is None):
            raise ValueError(f"Undefined comparison for {name} on {k}")
    return dict(id=name, scores=row, work=work)


def put(folder, item):
    folder.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=folder, delete=False) as f:
        json.dump(item, f, allow_nan=False, sort_keys=True)
    Path(f.name).replace(folder / (item["id"] + ".json"))


def summary(keys, ref, rows):
    def group(selected):
        mix = [k for k in selected if ref[k]["core_auc"] is not None]
        out = {}
        for tag in METRICS:
            names = [k for k in mix if ref[k][tag] is not None]
            a = [ref[k][tag] for k in names]
            b = [rows[k]["scores"][tag] for k in names]
            out[tag] = dict(n=len(names), recto=mean(a), cube=mean(b),
                            wins=sum(j>i for i, j in zip(a, b)),
                            ties=sum(j==i for i, j in zip(a, b)))
        def beats(t):
            return t["core_auc"] > max(t["core_low_offset_auc"], t["core_high_offset_auc"])
        out["above_both_shifts"] = dict(recto=sum(beats(ref[k]) for k in mix),
                                       cube=sum(beats(rows[k]["scores"]) for k in mix))
        return out
    return dict(all=group(keys), without_close=group([k for k in keys if k not in CLOSE]),
                **{g: group([k for k in keys if k.startswith(g)]) for g in GROUPS})


def collect(folder, evaluation, *, face=False):
    scorer, _, ref, keys = evaluation
    rows = {}
    for name in keys:
        d = json.loads((folder / (name + ".json")).read_text())
        if (d["id"] != name or d["work"]["reader"] != DIGEST
                or d["work"].get("face", False) != face
                or d["work"]["raw_sha256"] != scorer.SAMPLES[name][0]):
            raise ValueError(f"Stale result for {name}")
        rows[name] = d
    return dict(groups=summary(keys, ref, rows), cubes=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recto", type=Path, help="Pinned Recto checkout")
    parser.add_argument("output", type=Path)
    parser.add_argument("--root", type=Path, help="Rebuilt benchmark, defaults to recto/benchmark")
    parser.add_argument("--weights", type=Path, default=Path("reader-v3.pth"))
    parser.add_argument("--fetch-weights", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--keep", action="store_true", help="Keep all 39 predicted byte volumes")
    parser.add_argument("--face", action="store_true", help="Use Ink Cube automatic direction")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    evaluation = reference(args.recto)
    if args.collect:
        print(json.dumps(collect(args.output, evaluation, face=args.face), indent=2, allow_nan=False))
        return
    root = args.root or args.recto / "benchmark"
    model = reader(args.weights, fetch=args.fetch_weights, threads=args.threads)
    count = 0
    for name in evaluation[3]:
        path = args.output / (name + ".json")
        if path.is_file():
            if json.loads(path.read_text())["work"].get("face", False) != args.face:
                raise ValueError("Use a separate output directory for each detector")
            continue
        path = root / ("cubes" if name.startswith("B") else "extra") / (name + ".npz")
        with np.load(path, allow_pickle=False) as data:
            stored, work = predict(data["ct"], model, face=args.face)
            item = measure(name, data, stored, work, evaluation)
        put(args.output, item)
        if args.keep:
            np.save(args.output / (name + ".npy"), stored)
        print(name, work["byte_sha256"], round(work["wall_s"], 2), flush=True)
        count += 1
        if count == args.limit:
            return


if __name__ == "__main__":
    main()
