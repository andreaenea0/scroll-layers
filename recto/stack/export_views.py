"""CT views and fixed-box checks at the sites listed in the Interleaf release."""

import argparse
import csv
import io
import json
import zipfile
from pathlib import Path

import numpy as np

from recto.stack.exports import CASES, methods
from recto.stack.input import Scan, measure
from recto.stack.ridge_eval import dense_rays
from recto.winding.data import sample
from recto.winding.panels import overlay, rays, surface, xy
from recto.winding.physical import crossings
from recto.winding.solver import inside


def boxes(archive, n, a, b):
    with zipfile.ZipFile(archive) as src:
        text = src.read("Interleaf-Meshes/results2/raw-ct.csv").decode()
    key = f"interleaf-{n:04}-{a:03}-{b:03}"
    return [
        np.array([int(r[k]) for k in "xyz"])
        for r in csv.DictReader(io.StringIO(text))
        if r["surface"] == key
    ]


def check(v, f, outputs, regions):
    """Match both geometry and cropped positions before measuring the 3-point CT average."""
    g = dense_rays(f)
    p, d, t = [g[k] for k in ("p", "d", "t")]
    mid = p + d * (t * 0.5)[:, None]
    depths = {
        k: crossings(p, d, t, q)
        for k, q in outputs.items()
        if k in ("interleaf", "ridge", "review", "local_ridge")
    }
    depths["midpoint"] = t * 0.5
    results = []
    for box in regions:
        valid = ((mid >= box) & (mid < box + 384)).all(-1)
        use = valid & np.isfinite(depths["interleaf"]) & np.isfinite(depths["ridge"])
        record = dict(
            origin_xyz=box.tolist(), eligible=int(valid.sum()), paired=int(use.sum()), stats={}
        )
        for name, z in depths.items():
            shared = use & np.isfinite(z)
            if not shared.any():
                continue

            def values(shift):
                k = z[shared, None] + np.array([-1.0, 0.0, 1.0])[None, :] + shift
                loc = p[shared, None] + k[:, :, None] * d[shared, None]
                return sample(v, "raw", loc).mean(axis=1)

            raw = values(0)
            before = values(-6)
            after = values(6)
            record["stats"][name] = dict(
                n=len(raw),
                mean=round(float(raw.mean()), 4),
                low=round(float(before.mean()), 4),
                high=round(float(after.mean()), 4),
                peak=int(((raw > before) & (raw > after)).sum()),
            )
        results.append(record)
    return results


def picture(v, a, f, outputs, folder, box, k):
    # Use the exact reported transverse cut for PHerc. 139. For other cases,
    # use the published mesh vertex nearest its chosen 384-cube center.
    q = outputs["interleaf"]
    ok = inside(q) & ((q >= box) & (q < box + 384)).all(-1)
    if not ok.any():
        raise ValueError("Check Interleaf cube")
    pts = q[ok].astype(float)
    ref = (
        np.array([4030, 2540, 3410])
        if a == 46
        else np.rint(pts[np.linalg.norm(pts - (box + 192), axis=-1).argmin()]).astype(int)
    )
    plane = xy(v, ref, width=420, height=300)
    # Anchor the rectangular display with the same lower-grid UV for both solvers.
    refmid = f["Q"] + f["N"] * f["span"][..., None] * 0.5
    sel = f["active"]
    rr, cc = np.where(sel)
    idx = np.linalg.norm(refmid[sel] - ref, axis=-1).argmin()
    r = int(np.clip(rr[idx], 8, len(sel) - 9))
    c = int(np.clip(cc[idx], 11, sel.shape[1] - 12))
    ray = rays(f, r, c, step=20, w=21, h=15)
    panel = dict(xyz=ref.tolist(), row=r, col=c, pixels={})
    for name, color in [("interleaf", "#ffc24a"), ("ridge", "#46ffcd")]:
        mesh = outputs[name]
        img, n = surface(v, ray, mesh)
        panel["pixels"][name] = n
        fname = f"exports-{a}-{k}-{name}"
        img.save(folder / (fname + "-surface.png"))
        overlay(plane, mesh, color).save(folder / (fname + "-xy.png"))
    return panel


def run(v, a, b, f, outputs, archive, out):
    crops = boxes(archive, v.number, a, b)
    if len(crops) != 4:
        raise ValueError("Expected four boxes from the published comparison")
    result = check(v, f, outputs, crops)
    for k in [0, 2, 3] if a == 49 else [0]:
        result[k]["display"] = picture(v, a, f, outputs, out, crops[k], k)
    text = json.dumps(result, indent=2, allow_nan=False)
    (out / f"exports-{a}.json").write_text(text + "\n", encoding="utf-8")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--m7-139", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    for n, a, b in CASES:
        v = Scan(n, args.fetch, online=True, m7=args.m7_139 if n == 139 else None)
        f = measure(v, a, b, 1)[0]
        output = methods(v, a, b, f, args.archive)
        run(v, a, b, f, output, args.archive, args.out)


if __name__ == "__main__":
    main()
