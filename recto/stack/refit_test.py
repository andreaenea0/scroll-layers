"""Refine the same published grids with Scroll Layers and HoloLock 0.5.1."""

import argparse
import hashlib
import itertools
import json
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from recto.flow.volume import TILE, decode
from recto.stack.atlas_eval import patches
from recto.stack.export_views import boxes
from recto.stack.exports import CASES, count, released
from recto.stack.input import Scan
from recto.stack.refit import Crop, adjust
from recto.stack.ridge_eval import collect, dense_rays, metrics, targets
from recto.winding.data import read_xyz, save
from recto.winding.physical import crossings
from recto.winding.solver import bracket, check, inside


def volume(v, lo, hi):
    kind = "raw"
    v.validate(kind)
    T = TILE[kind]
    lo = np.array(lo, dtype=int)
    hi = np.array(hi, dtype=int)
    if (lo < 0).any() or (hi > np.array(v.shape)).any():
        raise ValueError("bad volume box")
    raw = np.zeros(tuple(hi - lo), np.uint8)

    def block(k):
        start = T * np.array(k)
        l = np.maximum(start, lo)
        h = np.minimum(start + T, hi)
        data = v.read(kind, "/".join(map(str, k)))
        if data is not None:
            raw[tuple(map(slice, l - lo, h - lo))] = decode(data, T)[
                tuple(map(slice, l - start, h - start))
            ]

    with ThreadPoolExecutor(4) as pool:
        list(
            pool.map(
                block, itertools.product(*(range(a // T, (b - 1) // T + 1) for a, b in zip(lo, hi)))
            )
        )
    return raw


def crop(q, lo, hi, pad=0):
    keep = inside(q) & ((q >= lo + pad) & (q < hi - pad)).all(-1)
    q = np.where(keep[..., None], q, -1)
    if not keep.any():
        return q[:1, :1]
    i, j = np.where(keep)
    return q[i.min() : i.max() + 1, j.min() : j.max() + 1]


def references(v, a, b, cache):
    f = bracket(v.grid(a)[0], v.grid(b)[0])
    f["active"] = f["ok"] & (f["span"] > 4) & (f["span"] < 80)
    g = dense_rays(f)
    h, _ = collect(g, patches(cache, v, v.online), v.keys["raw"])
    return targets(g, h)[0]


def selected(v, q, rois, ref):
    p, d, t, z = [ref[k] for k in ("p", "d", "t", "depth")]
    x = p + d * z[:, None]
    orig = crossings(p, d, t, q)
    cover = np.isfinite(orig)
    ref_ctrs = x[cover].astype(int) // 384
    bins, amount = np.unique(ref_ctrs, axis=0, return_counts=True)
    fixed = list(rois)
    add = []
    for i in np.argsort(-amount, kind="stable"):
        lo = bins[i] * 384
        if (
            any((np.abs(q - lo) < 384).all() for q in fixed + add)
            or (lo + 384 > v.shape[::-1]).any()
        ):
            continue
        add.append(lo)
        if len(add) >= 5:
            break
    for m, lo in enumerate(fixed + add):
        hi = lo + 384
        cropped = crop(q, lo, hi, pad=16)
        mask = cover & ((x >= lo + 32) & (x < hi - 32)).all(-1)
        if not len(cropped) or min(cropped.shape[:2]) < 2:
            continue
        trial = {k: w[mask] for k, w in ref.items()}
        pred = crossings(trial["p"], trial["d"], trial["t"], cropped)
        trial = {k: w[np.isfinite(pred)] for k, w in trial.items()}
        yield m, lo, cropped, trial


def scale(path, n, a, b):
    key = f"Interleaf-Meshes/results2/interleaf-{n:04d}-{a:03d}-{b:03d}.tifxyz/meta.json"
    with zipfile.ZipFile(path) as archive:
        return json.loads(archive.read(key))["scale"]


def example(path, v, out):
    q = released(path, v, 46, 47)
    lo = boxes(path, v.number, 46, 47)[0]
    ct = volume(v, lo[::-1], lo[::-1] + 384)
    src = out / "start.tifxyz"
    save(src, crop(q, lo, lo + 384, pad=16), scale(path, v.number, 46, 47), v.plan["volume"])
    np.save(out / "ct.npy", ct)
    return dict(origin=lo.tolist(), ct_sha256=hashlib.sha256(ct).hexdigest())


def solutions(v, lo, q, spacing, snap_sigma=12.0):
    from hololock.refine import refine_tifxyz_directory

    ct = volume(v, lo[::-1], lo[::-1] + 384)
    with TemporaryDirectory() as temp:
        path = Path(temp)
        src = path / "raw.tifxyz"
        save(src, q, spacing, v.plan["volume"])
        refine_tifxyz_directory(
            src, ct, lo_xyz=lo, out_dir=path / "fit", snap_smooth_sigma=snap_sigma
        )
        files = list((path / "fit" / "tifxyz").glob("*/x.tif"))
        if len(files) != 1:
            raise ValueError("Check HoloLock outputs")
        hx = read_xyz(files[0].parent)
        if hx.shape != q.shape:
            raise ValueError("Check HoloLock dimensions")
    local = Crop(ct, lo)
    u, _ = adjust(local, q)
    w, _ = adjust(local, q, 2)
    return ct, hx, u, w


def trial(v, lo, q, t, spacing, snap_sigma=12.0):
    ct, hx, u, w = solutions(v, lo, q, spacing, snap_sigma)
    result = dict(
        origin=lo.tolist(),
        vertices=int(inside(q).sum()),
        n=int(len(t["t"])),
        input=metrics(t, q),
        hololock=metrics(t, hx),
        refit=metrics(t, u),
        double=metrics(t, w),
        ct_sha256=hashlib.sha256(ct).hexdigest(),
    )
    result["flags"] = [int(check(x, q)[0].sum()) for x in [hx, u]]
    return result


def interval(v, a, b, path, ref, snap_sigma=12.0, crops_only=False):
    q = released(path, v, a, b)
    rois = boxes(path, v.number, a, b)
    spacing = scale(path, v.number, a, b)
    result = dict(spacing=spacing, boxes=[], full={})
    if snap_sigma != 12.0:
        result["snap_smooth_sigma"] = snap_sigma
    for m, lo, cropped, t in selected(v, q, rois, ref):
        entry = dict(index=m, origin=lo.tolist(), n=len(t["t"]))
        if len(t["t"]):
            entry.update(trial(v, lo, cropped, t, spacing, snap_sigma))
        result["boxes"].append(entry)
    if crops_only:
        return result
    p, d, t, z = [ref[k] for k in ("p", "d", "t", "depth")]
    orig = crossings(p, d, t, q)
    selected_rays = np.isfinite(orig)
    result["full"]["input"] = count(orig, z, selected_rays)
    for k, name in [(1, "refit"), (2, "double")]:
        out, report = adjust(v, q, step=k)
        result["full"][name] = count(crossings(p, d, t, out), z, selected_rays)
        result[name] = report
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument(
        "--snap-sigma", type=float, default=12.0, help="HoloLock snap smoothing in grid cells"
    )
    parser.add_argument("--crops-only", action="store_true")
    parser.add_argument("--cached", action="store_true", help="Use cached inputs only")
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument(
        "--example", action="store_true", help="Save the input crop of the first case"
    )
    choice.add_argument("--atlas", type=Path, help="ATLAS-15k cache for the benchmark")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    if args.example:
        print(
            json.dumps(
                example(args.archive, Scan(139, args.fetch, online=not args.cached), args.out)
            )
        )
        return
    for n, a, b in CASES:
        v = Scan(n, args.fetch, online=not args.cached)
        record = interval(
            v, a, b, args.archive, references(v, a, b, args.atlas), args.snap_sigma, args.crops_only
        )
        dest = args.out / f"{n}-{a}-{b}.json"
        dest.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(dest, flush=True)


if __name__ == "__main__":
    main()
