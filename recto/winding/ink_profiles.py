"""Audit depth spread on labelled surface normals, using predictions only at scoring time.

The off-surface samples have no ink labels. Their association with the SOURCE
labels measures persistence of that pattern, not a neighbouring-sheet FPR.
Compare with point and band AUC, and inspect both signs at each distance.
For a reproducible negative control broadcast the centre scores to all depths.
This keeps centre AUC unchanged and retains 100% of the centre contrast.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score, roc_auc_score

from .disk_ct import volume
from .ink_841 import axis, points, targets
from .ink_1447 import test_grid
from .ink_argus import reader
from .ink_tiles import evaluate


def review_offsets(voxel_um=9.366):
    """Keep the nine benchmark columns first. Append the six Bridge probes."""
    far = np.array([-140, -92.5, -45, 45, 92.5, 140])
    return np.r_[np.arange(-4, 5), far / voxel_um]


def bleed_review(y, scores, offsets, tiles=None, voxel_um=9.366):
    """One segment, raw N×D probabilities, signed offsets in native voxels.

    Compare probes on ink normals with probes on annotated blank normals
    in the same tile. Weight tiles by their positive count so both classes
    have the same spatial mix. The centre threshold is descriptive only.
    """
    y = np.asarray(y)
    d = np.asarray(offsets, dtype=float)
    x = np.asarray(scores, dtype=float)
    if (
        y.ndim != 1
        or d.ndim != 1
        or x.shape != (len(y), len(d))
        or not np.isin(y, [0, 1]).all()
        or not np.isfinite(d).all()
        or len(np.unique(d)) != len(d)
        or (d == 0).sum() != 1
        or not np.isfinite(x).all()
        or (x < 0).any()
        or (x > 1).any()
        or not np.isfinite(voxel_um)
        or voxel_um <= 0
    ):
        raise ValueError("Check labels, probabilities, offsets and pitch")
    y = y.astype(bool)
    t = np.zeros(len(y), int) if tiles is None else np.asarray(tiles)
    if t.shape != y.shape or not y.any() or y.all():
        raise ValueError("One tile ID per row and both label classes required")
    w = np.zeros(len(y))
    for tid in np.unique(t):
        mask = t == tid
        n_ink, n_blank = (mask & y).sum(), (mask & ~y).sum()
        if not n_ink or not n_blank:
            raise ValueError("Every tile must contain both classes")
        w[mask & ~y] = n_ink / n_blank
    w /= y.sum()
    centre = int(np.flatnonzero(d == 0)[0])
    pos = x[y, centre]
    target = 0.8 * len(pos)
    cut = np.sort(pos)[-int(np.ceil(target))]
    tie = (target - (pos > cut).sum()) / (pos == cut).sum()
    hits = (x > cut) + tie * (x == cut)
    ink_hit, blank_hit = hits[y].mean(axis=0), w @ hits
    hit_delta = ink_hit - blank_hit
    delta = x[y].mean(axis=0) - w @ x
    # Pooled source-label AUC, with half credit for ties.
    ranks = rankdata(x, axis=0)
    auc = (ranks[y].mean(axis=0) - (y.sum() + 1) / 2) / (~y).sum()

    def relative(a, k):
        return float(a[k] / a[centre]) if a[centre] > 1e-12 else None

    rows = [
        dict(
            vox=float(d[k]),
            um=float(d[k] * voxel_um),
            source_auc=float(auc[k]),
            ink_hit80=float(ink_hit[k]),
            blank_hit80=float(blank_hit[k]),
            hit_contrast_retained=relative(hit_delta, k),
            probability_contrast_retained=relative(delta, k),
        )
        for k in np.argsort(d)
    ]
    out = dict(
        points=len(y),
        ink=int(y.sum()),
        cut80=float(cut),
        tie_weight=float(tie),
        center_probability_contrast=float(delta[centre]),
        center_hit_contrast=float(hit_delta[centre]),
        by_offset=rows,
    )
    far = np.abs(d * voxel_um) >= 44.999
    if far.any():
        probe = x[y][:, far]
        # ericnyt c322b77, src/recto_stos/eval_benchmark.py, lines 442–477.
        exact = review_offsets(voxel_um)[9:]
        out["off"] = dict(
            ericnyt_distances=bool(far.sum() == 6 and np.allclose(np.sort(d[far]), exact)),
            ink_fraction_ge_050=float((probe >= 0.5).mean()),
            ink_hit80=float(ink_hit[far].mean()),
            blank_hit80=float(blank_hit[far].mean()),
            peak_off_ge_center_on_ink=float((probe.max(axis=1) >= pos).mean()),
        )
    return out


def segment_stats(y, score, t, d, um):
    origin = np.where(d == 0)[0].item()
    near = np.abs(d) * um < 44.999

    def one(mask):
        a, b = y[mask], score[mask]

        def stat(v):
            return dict(
                auc=float(roc_auc_score(a, v)),
                ap=float(average_precision_score(a, v)),
                zeros=int((v == 0).sum()),
            )

        return dict(
            points=len(a),
            ink=int(a.sum()),
            point=stat(b[:, origin]),
            band=stat(b[:, near].max(1)),
            by_offset=[float(roc_auc_score(a, v)) for v in b[:, near].T],
        )

    return dict(
        **one(np.ones(len(y), bool)),
        tiles=[one(t == j) for j in np.unique(t)],
        spread=bleed_review(y, score, d, t, um),
    )


def distance_grid(um):
    """Match the two separate public protocols. The final six probes agree in μm."""
    if um == 9.366:
        return review_offsets(um)
    if um == 8.640:
        return np.r_[np.linspace(-28.0, 28.0, 7), [-140.0, -92.5, -45.0, 45.0, 92.5, 140.0]] / um
    raise ValueError("Check acquisition pitch")


def data(key, cache, online):
    if key in (0, 1, 2):
        root = cache / "benchmark841"
        p, n, y, t, r, c = points(root, list(targets)[key], online)
        return (
            p,
            n,
            y,
            t,
            volume("PHerc0841", "20250821151531", cache, online),
            axis(root, online),
            9.366,
            targets[list(targets)[key]],
        )
    (p, n, y, t, r, c, line), tiles = test_grid(cache, key, online)
    v = volume("PHerc1447", "20250521151220", cache, online)
    return p, n, y, t, v, line, 8.640, tiles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New numerical report directory")
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument(
        "--case",
        type=int,
        choices=[0, 1, 2, 58, 60],
        nargs="+",
        default=[0, 1, 2, 58, 60],
        help="Cases 0–2 are PHerc. 841. Cases 58 and 60 are PHerc. 1447.",
    )
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--fetch", type=Path)
    inputs.add_argument("--offline", type=Path)
    parser.add_argument("--dense", action="store_true")
    a = parser.parse_args()
    online = bool(a.fetch)
    read = reader(a.weights, fetch=online)
    a.out.mkdir(parents=True)
    for k in a.case:
        p, n, y, t, v, line, um, tiles = data(k, a.fetch or a.offline, online)
        d = distance_grid(um)
        q = (p[:, None, :] + d[None, :, None] * n[:, None, :]).reshape(-1, 3)

        def progress(i, total):
            if i % 10 == 0 or i == total:
                print(f"{k}  {i}/{total}", file=sys.stderr, flush=True)

        s, detail = evaluate(v, line, read, q, dense=a.dense, progress=progress)
        res = segment_stats(y, s.reshape(len(p), len(d)), t, d, um)
        row = dict(case=k, tile_starts=tiles, offsets_vox=d.tolist(), **detail, **res)
        (a.out / f"case-{k}.json").write_text(json.dumps(row, indent=2, allow_nan=False) + "\n")
        print(
            json.dumps(
                {"case": k, "point": res["point"], "band": res["band"], "off": res["spread"]["off"]}
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
