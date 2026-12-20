"""Evaluate the frozen CT and second-trace corrections on native 20-voxel charts.

Process the detached, punctured inputs and store every proposed result before
reopening the originals for scoring. Requires Linux and the pinned VC3D CLI.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
import time

import numpy as np
from scipy.spatial import cKDTree

from scroll_layers._patch import _extend
from scroll_layers.overlap import Donor, refine
from scroll_layers.refit import refit
from scroll_layers.scan import NativeScan
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from scroll_layers.volume import _HOST
from .overlap_trial import ROOT, digest, encode, errors, geometry, summary
from .paired_inputs import VOLUMES, choose, hide, hole, inputs, MANIFEST
from .refit_trial import revision

SITES = "bbadc19f8702360de23128b2492908c66eea9e22b0834c3f3ac4e7710d741a19"
APP = "11ca9b627d1f8783e37eed6073c7f63338b4ab95b4bb22c45850091684995c4e"
GROW = "d0c9f5a3cd607f4966a96ad707974325d899dceb3f0fd6b9f5356530b43e9629"
METHODS = ("native", "biharmonic", "ct", "donor", "combined")
UM = 9.362


def version():
    refs = ("bench/paired_inputs.py", "bench/paired_trial.py", "bench/paired-inputs.json",
            "scroll_layers/tifxyz.py")
    return dict(revision(), **{f: sha256((ROOT/f).read_bytes()).hexdigest() for f in refs})


def volume(scan, m7=False):
    base = f"https://{_HOST}/{scan}"
    identifier = VOLUMES[scan]
    if m7:
        return (f"{base}/representations/predictions/surfaces/"
                f"{identifier}-surface-20260413222639-surface-m7-L0-th0.2.zarr")
    return f"{base}/volumes/{identifier}-9.362um-1.2m-113keV-masked.zarr"


def check_app(path):
    # Use a trusted, locally extracted official package. These checks identify
    # the particular executable and launcher that performed the measurements.
    app = path.resolve(strict=True)
    for f, h in ((app, APP), (app.parent/"usr/bin/vc_grow_seg_from_seed", GROW)):
        if sha256(f.read_bytes()).hexdigest() != h:
            raise ValueError(f"Different VC3D build at {f.name}")
    return app


def inpaint(runner, p, m7):
    """The input uses (-1,-1,-1) sentinels. Never send a mask over filled positions."""
    with TemporaryDirectory() as tmp:
        work = Path(tmp).resolve()
        src, out = work/"punched.tifxyz", work/"fill.tifxyz"
        valid = (p >= 0).all(-1)
        write_tifxyz(work/"base.tifxyz", p, valid, pitch=(20., 20.), voxel_um=UM)
        src.mkdir()
        for f in ("x.tif", "y.tif", "z.tif", "meta.json"):
            shutil.copyfile(work/"base.tifxyz"/f, src/f)
        params = dict(generations=0, mode="resume", step_size=20., min_area_cm=0.,
                      use_cuda=False, thread_limit=1, voxelsize=UM, cache_size=256000000)
        (work/"params.json").write_text(json.dumps(params, sort_keys=True))
        command = [runner, "vc_grow_seg_from_seed", "--volume", m7, "--target-dir", out,
                   "--params", work/"params.json", "--resume", src, "--inpaint",
                   "--resume-opt", "skip", "--segment-name", "fill", "--rng-seed", "20261220"]
        subprocess.run(command, cwd=work, timeout=710, check=True, stdout=subprocess.DEVNULL,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
        xyz, ok, info = read_tifxyz(out)
        if (xyz.shape != p.shape or not ok.all() or not np.array_equal(xyz[valid], p[valid])
                or not np.allclose(info["scale"], .05, atol=1.e-7, rtol=0.)):
            raise ValueError("Check original coordinates, holes and output mask")
        return xyz


def load_blind(out):
    data = (out/"sites.json").read_bytes()
    if sha256(data).hexdigest() != SITES:
        raise ValueError("Different blind input selection")
    doc = json.loads(data)
    if doc["manifest"] != MANIFEST:
        raise ValueError("Different public surface pins")
    blank = {}
    for key, spec in doc["files"].items():
        p = np.load(out/"blind"/spec["name"], allow_pickle=False)
        if p.dtype != np.dtype("<f4") or digest(p) != spec["digest"]:
            raise ValueError("Check punctured mesh")
        blank[key] = p
    for site in doc["records"].values():
        sl, missing = hole(site)
        p = blank[site["source"]][sl]
        if (not (p[missing] == -1.).all() or not (p[~missing] >= 0.).all()
                or site["source"] == site["donor"]):
            raise ValueError("Unexpected blind inputs")
    return doc["records"], blank


def read(path, key, src, known, p):
    with np.load(path, allow_pickle=False) as rec:
        info = json.loads(str(rec["info"]))
        if (info["sources"] != src or info["sites"] != SITES or info["id"] != key or
                info["inpaint"] != GROW or info["original"] != digest(p)):
            raise ValueError(f"Changed trial {key}")
        arrays = {m: rec[m] for m in METHODS}
    for name, grid in arrays.items():
        if (grid.shape != p.shape or grid.dtype != p.dtype or not np.isfinite(grid).all()
                or (grid < 0.).any() or digest(grid) != info["results"][name]
                or not np.array_equal(grid[known], p[known])):
            raise ValueError(f"Check prediction {key} {name}")
    return info, arrays


def fit_one(native, p, mask, ct, donor):
    # An unweighted smooth fill controls for the effect of geometry alone.
    wet = p.astype(float)
    wet[mask] = 0.
    _extend(wet, ~mask, mask)
    t = time.process_time()
    q, ok, c = refit(ct, p, native, pitch=20., voxel_um=UM, support="strict")
    seconds_ct = time.process_time()-t
    if not ok.all() or len(c) != 1:
        raise ValueError("Check CT correction")
    t = time.process_time()
    r, valid, d = refine(p, native, [donor], pitch=20.)
    seconds_donor = time.process_time()-t
    if not valid.all() or len(d) != 1:
        raise ValueError("Check second trace")
    arrays = dict(native=native, biharmonic=wet.astype("<f4"), ct=q, donor=r,
                  combined=r if d[0]["status"] == "refined" else q)
    return arrays, dict(ct=c[0], donor=d[0], ct_cpu_s=seconds_ct, donor_cpu_s=seconds_donor)


def predict(args):
    runner = check_app(args.apprun)
    records, blank = load_blind(args.out)
    directory = args.out/"predictions"
    directory.mkdir(exist_ok=True)
    sources = version()
    scans = {}
    start = time.monotonic()
    last, index = None, None
    for key in sorted(records)[args.first::args.stride]:
        site = records[key]
        path = directory/(key+".npz")
        sl, missing = hole(site)
        p = blank[site["source"]][sl].copy()
        if path.exists():
            read(path, key, sources, ~missing, p)
            continue
        if args.seconds and time.monotonic()-start >= args.seconds:
            break
        s = site["scan"]
        if args.m7 is not None:
            m7 = (args.m7/(s+".zarr")).resolve(strict=True)
        elif args.fetch:
            m7 = volume(s, True)
        else:
            raise ValueError("Supply the local M7 root or explicitly permit downloads")
        if s not in scans:
            scans[s] = NativeScan(volume(s), args.ct, fetch=args.fetch)
        if site["donor"] != last:
            last = site["donor"]
            index = Donor(blank[last])
        t = time.monotonic()
        native = inpaint(runner, p, m7)
        wall = time.monotonic()-t
        arrays, extra = fit_one(native, p, missing, scans[s], index)
        doc = dict(id=key, sites=SITES, original=digest(p), sources=sources,
                   inpaint=GROW, inpaint_wall_s=wall, **extra,
                   results={k: digest(q) for k, q in arrays.items()})
        tmp = path.with_suffix(".partial")
        with tmp.open("wb") as stream:
            np.savez_compressed(stream, **arrays, info=json.dumps(doc, allow_nan=False))
        read(tmp, key, sources, ~missing, p)
        tmp.rename(path)
        print("Saved", key, flush=True)


def summarize(keys, scores, groups):
    """Report all test positions, with no deletion for either kind of abstention."""
    result = {}
    base = np.hstack([scores[k]["native"] for k in keys])
    for name in METHODS:
        e = np.hstack([scores[k][name] for k in keys])
        row = summary(e, base)
        delta = np.array([scores[k][name].mean()-scores[k]["native"].mean() for k in keys])
        row.update(improved=int((delta < 0.).sum()), worse=int((delta > 0.).sum()),
                   unchanged=int((delta == 0.).sum()), mean_gap_change=float(delta.mean()))
        result[name] = row
    counts = dict(gaps=len(keys), sources=len({groups[k]["source"] for k in keys}))
    return dict(counts=counts, methods=result)


def blocks(records, scores):
    """Exploratory paired bootstrap over components linked by a common trace."""
    labels = sorted({s[k] for s in records.values() for k in ("source", "donor")})
    tags = {k: i for i, k in enumerate(labels)}
    for v in records.values():
        u, w = tags[v["source"]], tags[v["donor"]]
        for k in tags:
            if tags[k] == w:
                tags[k] = u
    units = sorted(set(tags.values()))
    summaries = []
    for group in units:
        keys = [k for k, s in records.items() if tags[s["source"]] == group]
        sums = [sum(float(scores[k][m].sum()) for k in keys) for m in METHODS]
        summaries.append([sum(len(scores[k]["native"]) for k in keys), *sums])
    draw = np.random.default_rng(20261220).integers(len(units), size=(10000, len(units)))
    sampled = np.array(summaries)[draw].sum(axis=1)
    d = (sampled[:, 1:]-sampled[:, 1:2])/sampled[:, :1]
    return dict(groups=len(units), positions=[int(x[0]) for x in summaries],
                delta={m: np.percentile(d[:, i], [2.5, 97.5]).tolist()
                       for i, m in enumerate(METHODS)})


def score(args):
    groups, blank = load_blind(args.out)
    src = version()
    # Verify the full prediction set before loading any scoring coordinates.
    saved = {}
    for key, site in groups.items():
        sl, missing = hole(site)
        p = blank[site["source"]][sl]
        saved[key] = read(args.out/"predictions"/(key+".npz"), key, src, ~missing, p)
    meshes, pairs = inputs(args.cache)
    if choose(meshes, pairs) != groups:
        raise ValueError("Check blind selection")
    punched = hide(meshes, groups)
    if not all(np.array_equal(v, punched[k]) for k, v in blank.items()):
        raise ValueError("Check exclusions on all donor surfaces")
    rows, scores = {}, {}
    last, index = None, None
    for key, site in sorted(groups.items()):
        sl, missing = hole(site)
        ref = meshes[site["source"]][sl]
        info, arrays = saved[key]
        if site["donor"] != last:
            last = site["donor"]
            donor = blank[last]
            index = cKDTree(donor[(donor >= 0.).all(-1)])
        close = index.query(ref[missing])[0]
        scores[key] = {m: errors(ref, grid, missing) for m, grid in arrays.items()}
        row = {m: summary(e, scores[key]["native"]) for m, e in scores[key].items()}
        quality = geometry(arrays["native"], arrays["combined"], missing)
        details = {k: info[k] for k in ("ct", "donor", "results", "inpaint_wall_s",
                                        "ct_cpu_s", "donor_cpu_s")}
        rows[key] = dict(**details, metrics=row, combined_motion=quality,
                         donor_vertices_within_001=int((close < .01).sum()))
    sets = {"all": sorted(groups)}
    for s in sorted({v["scan"] for v in groups.values()}):
        sets[s] = [k for k, v in groups.items() if v["scan"] == s]
    for r in sorted({v["radius"] for v in groups.values()}):
        sets[f"r{r}"] = [k for k, v in groups.items() if v["radius"] == r]
    for key in ("ct", "donor"):
        for active in (True, False):
            group = [k for k in groups if (rows[k][key]["status"] == "refined") == active]
            if group:
                sets[key+("_applied" if active else "_deferred")] = group
    summary_table = {k: summarize(v, scores, groups) for k, v in sets.items()}
    checks = {m: dict(Counter(v[m]["status"] for v in rows.values())) for m in ("donor", "ct")}
    out = dict(sites=SITES, manifest=MANIFEST, sources=src, inpaint=GROW, checks=checks,
               scores=summary_table, uncertainty=blocks(groups, scores), records=rows)
    with (args.out/"results.json").open("xb") as f:
        f.write(encode(out))
    for label in ("all", "PHerc0500P2", "PHerc0814"):
        for method, row in summary_table[label]["methods"].items():
            print(label, method, round(row["mean"], 4), row["over4"], row["over8"],
                  row["improved"], row["worse"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, help="original public meshes for scoring")
    parser.add_argument("--ct", type=Path, help="native CT block cache for prediction")
    parser.add_argument("--apprun", type=Path, help="trusted 728f25b Linux x86-64 AppRun")
    parser.add_argument("--m7", type=Path, help="local root with SCAN.zarr subdirectories")
    parser.add_argument("--fetch", action="store_true", help="permit public CT and M7 access")
    parser.add_argument("--seconds", type=int, help="pause between trials after this time")
    parser.add_argument("--first", type=int, default=0)
    parser.add_argument("--stride", type=int, default=1)
    args = parser.parse_args()
    if args.phase == "predict":
        if not (args.ct and args.apprun and 0 <= args.first < args.stride):
            parser.error("Pass --ct, --apprun and a valid slice")
        predict(args)
    else:
        if not args.cache:
            parser.error("Pass --cache for scoring")
        score(args)


if __name__ == "__main__":
    main()
