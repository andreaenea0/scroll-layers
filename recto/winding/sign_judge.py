"""Evaluate only published boxes using Chase Hendrick's released O5 classifier.

Use a separately obtained pinned icdar_train.py for inference. No prose
model, fitting or inferred sign sequences. The output is aggregate counts.
"""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from .ink_signs import Canvas, COUNTS

PY_SHA = "3cc4efaec71498acb95a2172b1f62f53ae3dabba40045a59190f496488b2f8db"
O5 = {
    "cb128": [
        "6d01e2dae944a957a2d60c1f7e0d493d9b41e37f45eb390bdb4ab5d29e8d3ace",
        "6f30048298e21dd86306e7d2f59c73870e87f7fc215229dcc5cc68d5f5e62150",
    ],
    "cs128s0": [
        "4b53a47acca43cabbbcc93ff0439a39cd5d7ca08c55c75a2452d1bfc41731254",
        "0b81ce1ed27205de5e869f44a945f2bc7ffbdc4279110beb6b11bc35c2ff134a",
    ],
    "cs128s1": [
        "fca2e364ff36e49c7964f3cb7f6a27e111023b46f8b8a394eca26c8143d5372b",
        "804670af8355bf4c9991c1a7976fb22aa02cb2c7ea0a2405e08d25d6f04f4647",
    ],
}
ALPHABET = "ΑΒΓΔΕΖΗΘΙΚΛΜΝΞΟΠΡΣΤΥΦΧΨΩ"


def check(path, expected):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError("Check " + str(path))


def predictor(script, weights, threads=2):
    if threads < 1:
        raise ValueError("Use a positive thread count")
    check(script, PY_SHA)
    for k, (cfg, net) in O5.items():
        check(weights / k / "config.json", cfg)
        check(weights / k / "model.pt", net)
    spec = importlib.util.spec_from_file_location("o5_reference", script)
    code = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(code)
    if code.ALPHABET != ALPHABET:
        raise ValueError("Unexpected class order")
    # Limit the thread count used in predict_one without changing global os.
    code.os = SimpleNamespace(cpu_count=lambda: threads)
    folders = ",".join(str(weights / k) for k in O5)
    return lambda x: code.predict_folder(folders, x, device="cpu", batch=24)


def gray(value):
    """Use one box as the contrast window in O5's maplook convention."""
    z = np.asarray(value, dtype=float)
    if not np.isfinite(z).any():
        return np.full(z.shape, 152, "u1")
    valid = np.isfinite(z)
    z = np.where(valid, z, np.median(z[valid]))
    p, q = np.percentile(z, [2, 98])
    ink = np.clip((z - p) / (q - p), 0, 1) if p < q else 0.0 * z
    return np.rint(151.5 - 86.5 * ink).astype("u1")


def wins(logp, labels):
    """One or more permutations of labels. Equal identities never count."""
    i, j = np.triu_indices(logp.shape[0], k=1)
    a, b = labels[:, i], labels[:, j]
    correct = logp[i, a] + logp[j, b]
    swapped = logp[i, b] + logp[j, a]
    eligible = a != b
    return np.sum(eligible * ((correct > swapped) + 0.5 * (correct == swapped)), axis=1), int(
        eligible[0].sum()
    )


def test(rows, logp, permutations=10000):
    """Permute labels only within a canvas. Include every sign in that subset."""
    labels = np.array([ALPHABET.index(r["letter"]) for r in rows])
    logp = np.asarray(logp, dtype=float)
    if logp.shape != (len(rows), 24) or not np.isfinite(logp).all():
        raise ValueError("Prediction shape")
    labels_correct = logp.argmax(axis=1) == labels
    out = []
    scrolls = {}
    rng = np.random.default_rng(20261221)
    for k in sorted(set(r["canvas_id"] for r in rows)):
        idx = [i for i, r in enumerate(rows) if r["canvas_id"] == k]
        group = rows[idx[0]]["scroll"]
        y = np.broadcast_to(labels[idx], (1 + permutations, len(idx))).copy()
        if permutations:
            y[1:] = rng.permuted(y[1:], axis=1)
        w, n = wins(logp[idx], y)
        out.append(
            dict(
                canvas=k,
                signs=len(idx),
                correct=int(labels_correct[idx].sum()),
                pairs=n,
                wins=float(w[0]),
            )
        )
        if n > 0:
            previous, count = scrolls.get(group, (0, 0))
            scrolls[group] = (previous + w, count + n)
    result = dict(
        signs=len(rows),
        top1=int(labels_correct.sum()),
        pairs=sum(e["pairs"] for e in out),
        wins=sum(e["wins"] for e in out),
        canvases=out,
    )
    if scrolls:
        score = np.mean([w / n for w, n in scrolls.values()], axis=0)
        result["mean"] = float(score[0])
        if permutations:
            result["permutation_p"] = float(
                (1 + (score[1:] >= score[0]).sum()) / (1 + permutations)
            )
    return result


def score(canvases, logp):
    rows = [dict(r, scroll=a.scroll, canvas_id=a.number) for a in canvases for r in a.rows]
    pub = [
        i
        for i, r in enumerate(rows)
        if r["box_origin"] in ("published", "published_box_linked_to_announcement")
    ]
    prize = [i for i, r in enumerate(rows) if r["prize_3d"]]
    result = dict(all=test(rows, logp))
    for k, idx in [("author", pub), ("prize_3d", prize)]:
        result[k] = test([rows[i] for i in idx], logp[idx], 0)
    if (len(rows), len(pub), len(prize), result["all"]["pairs"]) != (52, 17, 14, 229):
        raise ValueError("Unexpected panel")
    return result


def run(canvases, infer, kind, images):
    crops = [gray(z) for z in images]
    if len(crops) != sum(COUNTS):
        raise ValueError("Missing crops")
    return {kind: score(canvases, infer(crops))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("script", type=Path, help="Pinned icdar_train.py")
    parser.add_argument("judge", type=Path, help="Directory containing cb128, cs128s0 and cs128s1")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing public canvas files")
    parser.add_argument(
        "--predictions", type=Path, help="Read completed CT scores instead of published maps"
    )
    a = parser.parse_args()
    canvases = [Canvas(a.cache, i, a.fetch) for i in range(1, 7)]
    infer = predictor(a.script, a.judge, a.threads)
    if a.predictions is None:
        images = [x for c in canvases for x in c.published()]
        result = run(canvases, infer, "published", images)
    else:
        images = {k: [] for k in ("center", "minus12", "plus12", "mesh")}
        for c in canvases:
            with np.load(a.predictions / f"canvas-{c.number}.npz", allow_pickle=False) as data:
                for k in images:
                    images[k].extend(c.maps(data[k]))
        result = {}
        for k, values in images.items():
            result.update(run(canvases, infer, k, values))
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
