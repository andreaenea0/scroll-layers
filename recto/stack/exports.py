"""Compare the published Interleaf exports and Scroll Layers using matched endpoints."""

import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import tifffile

from recto.stack.atlas_eval import Collector, patches
from recto.stack.input import Scan, measure
from recto.stack.ridge import STEP, refine, seed
from recto.stack.ridge_eval import collect, dense_rays, targets
from recto.winding.data import sha
from recto.winding.evaluate import baselines
from recto.winding.physical import crossings
from recto.winding.solver import inside, prune

CASES = [(139, 46, 47), (139, 49, 51), (1447, 58, 60), (1447, 60, 62)]
ARCHIVE = "a8d1f1a81878db36582fc1eaab088efe1e12d6829a10d6a552f388884c4ca455"


def released(path, v, a, b):
    if hashlib.sha256(path.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError("Check Interleaf archive revision")
    with zipfile.ZipFile(path) as archive:
        prefix = f"Interleaf-Meshes/results2/interleaf-{v.number:04d}-{a:03d}-{b:03d}"

        def tif(k):
            return tifffile.imread(io.BytesIO(archive.read(prefix + ".tifxyz/" + k + ".tif")))

        q = np.stack([tif(k) for k in "xyz"], axis=-1)
        mask = tif("mask")
        rep = json.loads(archive.read(prefix + "-report.json"))
        if not (
            np.array_equal(inside(q), mask == 255)
            and int(inside(q).sum()) == rep["vertices"]
            and v.pitch == rep["voxel_um"]
        ):
            raise ValueError("Check mesh, validity mask and voxel spacing")
    return q


def arrival(ctx, q, t, *, interior=False):
    """All actual hits. Ignore trivial shared-edge duplication when counting folds."""
    h = ctx.read(q)
    ray = h["ray"]
    z = h["depth"]
    if interior:
        keep = (z >= 6) & (z <= t[ray] - 6)
        ray = ray[keep]
        z = z[keep]
    lo = np.full(len(t), np.inf)
    hi = np.full(len(t), -np.inf)
    np.minimum.at(lo, ray, z)
    np.maximum.at(hi, ray, z)
    return lo, hi


def count(pred, depth, mask):
    e = abs(pred[mask] - depth[mask])
    ok = np.isfinite(e)
    return dict(
        n=int(mask.sum()),
        available=int(ok.sum()),
        within1=int((e <= 1).sum()),
        within2=int((e <= 2).sum()),
        within4=int((e <= 4).sum()),
        median=round(float(np.median(e[ok])), 4) if ok.any() else None,
    )


def panel(cr, methods, regions):
    ctx = Collector(cr["p"], cr["d"], cr["t"], output=True)
    truth = cr["depth"]
    raw = {}
    strict = {}
    folds = {}
    try:
        for name, q in methods.items():
            raw[name] = crossings(cr["p"], cr["d"], cr["t"], q)
            lo, hi = arrival(ctx, q, cr["t"])
            ambiguity = (hi - lo) > 0.01
            strict[name] = np.where(
                ambiguity, np.inf, (lo + np.where(np.isfinite(hi), hi, 0.0)) * 0.5
            )
            folds[name] = ambiguity
    finally:
        ctx.close()
    result = {}
    for key, sel in regions.items():
        joint = sel & np.isfinite(raw["ridge"]) & np.isfinite(raw["interleaf"])
        confident = sel & np.isfinite(strict["ridge"]) & np.isfinite(strict["interleaf"])
        table = {}
        for name in methods:
            table[name] = dict(
                all=count(raw[name], truth, sel),
                paired=count(raw[name], truth, joint),
                single=count(strict[name], truth, sel),
                paired_single=count(strict[name], truth, confident),
                multiple=int((folds[name] & sel).sum()),
            )
        result[key] = table
    return result


def methods(v, a, b, f, archive):
    base = baselines(f)
    review, _ = seed(f, (v.number, a) == (139, 49))
    local = prune(base["local"], f["Q"])
    base.update(
        review=review,
        interleaf=released(archive, v, a, b),
        ridge=refine(f, review, v)[1],
        local_ridge=refine(f, local, v)[1],
    )
    return base


def evaluate(v, a, b, atlas, archive):
    f = measure(v, a, b, 1)[0]
    g = dense_rays(f)
    h, total = collect(g, patches(atlas, v, v.online), v.keys["raw"])
    cr, stats = targets(g, h)
    region = dict(full=np.ones(len(cr["t"]), bool))
    if (v.number, a) == (139, 49):
        edge = float(v.grid(50)[0][..., 0].max()) + 4
        region["outside_w050"] = cr["p"][:, 0] + cr["d"][:, 0] * cr["depth"] > edge
    if (v.number, a) == (1447, 58):
        # Exclude the suspect lower-mesh rectangle by grid location, without looking at outputs.
        from recto.stack.atlas_eval import distinct

        selected, _, _ = distinct(g, h)
        valid = g["active"]
        row, col = np.where(valid)
        use = selected & ((row % STEP != 0) | (col % STEP != 0))
        i, j = row[use] / STEP, col[use] / STEP
        region["outside_flagged"] = ~((i >= 30) & (i <= 219) & (j >= 250) & (j <= 360))
        if len(i) != len(cr["t"]):
            raise ValueError("Check target indexing")
    q = methods(v, a, b, f, archive)
    return dict(
        patches=total,
        targets=stats,
        digests={k: sha(x) for k, x in q.items()},
        scores=panel(cr, q, region),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Published Interleaf-Meshes.zip")
    parser.add_argument("out", type=Path, help="New JSON results directory")
    parser.add_argument("--fetch", type=Path, required=True, help="Native volume and mesh cache")
    parser.add_argument("--atlas", type=Path, required=True, help="Pinned ATLAS-15k shard cache")
    parser.add_argument(
        "--m7-139", type=Path, help="Optional complete sparse M7 Zarr for PHerc. 139"
    )
    parser.add_argument(
        "--case", choices=[str(a) for n, a, b in CASES], help="Run only this lower winding"
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new directory")
    args.out.mkdir(parents=True)
    for n, a, b in CASES:
        if args.case and args.case != str(a):
            continue
        v = Scan(n, args.fetch, online=True, m7=args.m7_139 if n == 139 else None)
        result = evaluate(v, a, b, args.atlas, args.archive)
        filename = args.out / f"{n}-{a}-{b}.json"
        filename.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(filename, flush=True)


if __name__ == "__main__":
    main()
