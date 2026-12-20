"""Evaluate the CPU refit with the comparison authors' standard Inpaint outputs."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import tarfile
import time

import numpy as np
import tifffile

from scroll_layers.refit import _joint
from scroll_layers.refit_cli import NineScan, NINE_URL
from scroll_layers.scan import NativeScan
from scroll_layers.volume import _HOST
from .overlap_inputs import (PITCH, TRUST, evaluation_arrays, grid, member,
                             read_public, windows)
from .overlap_pool import inputs, summarize, versions
from .overlap_trial import ROOT, digest, encode, errors, summary


VOLUMES = {
    "PHerc0009B": (NINE_URL, 9.604),
    "PHerc0139": ("20250728140407-9.362um-1.2m-113keV-masked.zarr", 9.362),
    "PHerc0800": ("20250521135224-8.640um-1.2m-116keV-masked.zarr", 8.64),
    "PHerc1447": ("20250521151220-8.640um-1.2m-116keV-masked.zarr", 8.64),
}
SOURCES = ("scroll_layers/_tangent.py", "scroll_layers/refit.py", "scroll_layers/refit_cli.py",
           "scroll_layers/transport.py", "scroll_layers/_profiles.py", "scroll_layers/screen.py",
           "scroll_layers/enclosure.cpp", "scroll_layers/kernels.cpp", "scroll_layers/lattice.py",
           "scroll_layers/span.py", "scroll_layers/scan.py", "scroll_layers/volume.py",
           "scroll_layers/_geometry.py", "bench/refit_trial.py")
POLICIES = {"strict": 0, "compact": 2}
EXCLUDED = "20260928183143"


def revision():
    return dict(versions(), **{f: sha256((ROOT/f).read_bytes()).hexdigest() for f in SOURCES})


def volume(acc, cache, fetch):
    name, um = VOLUMES[acc]
    if acc == "PHerc0009B":
        return NineScan(cache, fetch=fetch), name, um
    url = f"https://{_HOST}/{acc}/volumes/{name}"
    return NativeScan(url, cache, fetch=fetch), url, um


def read_cases(cache, fetch, paired):
    if paired:
        cases, _ = windows(cache, fetch)
        return {key: ("PHerc0009B", sid, mask.astype("u1"), original, off, PITCH, group)
                for key, (group, sid, _, original, off, mask) in cases.items()}
    with tarfile.open(fileobj=read_public(cache, TRUST, fetch), mode="r:gz") as source:
        _, pitches, table = inputs(source)
    return {key: (scan, sid, labels, base, sent, pitches[scan], "pool")
            for key, (scan, sid, labels, base, sent) in table.items()}


def _validate(x, off, mask, expected):
    if (x.shape != off.shape or x.dtype != off.dtype or digest(x) != expected
            or not np.isfinite(x).all() or (x[mask] < 0.).any()
            or not np.array_equal(x[~mask], off[~mask])):
        raise ValueError("Check saved coordinates and original positions")


def read_saved(path, key, case, source):
    acc, sid, labels, base, off, pitch, group = case
    with np.load(path, allow_pickle=False) as data:
        info = json.loads(str(data["record"]))
        if (info["sources"] != source or info["original"] != digest(base)
                or info["fill"] != digest(off) or info["key"] != key or info["pitch"] != pitch
                or info["labels"] != sha256(labels.tobytes()).hexdigest()):
            raise ValueError("Different source or inputs")
        result = {}
        for name in POLICIES:
            result[name] = data[name]
            _validate(result[name], off, labels > 0, info["methods"][name]["digest"])
    return result, info


def predict(cache, ct, out, fetch, paired, first=0, step=1):
    cases = read_cases(cache, fetch, paired)
    scans = {}
    out.mkdir(exist_ok=True, parents=True)
    source = revision()
    for key in sorted(cases)[first::step]:
        path = out/(key.replace("/", "-")+".npz")
        case = cases[key]
        if path.exists():
            read_saved(path, key, case, source)
            continue
        acc, sid, labels, base, off, pitch, group = case
        if acc not in scans:
            scans[acc] = volume(acc, ct, fetch)
        scan, url, um = scans[acc]
        start = time.process_time()
        both = _joint(scan, base, off, pitch, um, tuple(POLICIES.values()))
        elapsed = time.process_time()-start
        result, record = {}, {}
        for name, level in POLICIES.items():
            x, valid, rows = both[level]
            if not np.array_equal(x[labels == 0], base[labels == 0]):
                raise ValueError("Moved an original position")
            mask = labels > 0
            missing = mask & ~valid
            # Keep the entire denominator, including all abstentions.
            x[missing] = off[missing]
            digest_x = digest(x)
            _validate(x, off, mask, digest_x)
            result[name] = x
            record[name] = dict(digest=digest_x, decisions=rows, fallback=int(missing.sum()))
        info = dict(key=key, pitch=pitch, scan=acc, sid=sid, original=digest(base),
                    fill=digest(off), labels=sha256(labels.tobytes()).hexdigest(), sources=source,
                    methods=record, process_s=elapsed, url=url)
        tmp = path.with_suffix(".tmp")
        with tmp.open("wb") as stream:
            np.savez_compressed(stream, record=encode(info).decode(), **result)
        tmp.replace(path)
        read_saved(path, key, case, source)


def _effect(rows):
    # Clustered resampling of traces within scan preserves repeated runs
    # and counts of source traces per acquisition.
    groups = {}
    for r in rows:
        key = (r["scan"], r["segment"])
        x, y = r["off"], r["new"]
        groups.setdefault(key, np.zeros(4))
        groups[key] += [len(x), np.sum(y-x), int((y > 4).sum()-(x > 4).sum()),
                        int((y > 8).sum()-(x > 8).sum())]
    rng = np.random.default_rng(763311)
    totals = np.zeros((10000, 4))
    for acc in sorted({k[0] for k in groups}):
        g = np.array([groups[k] for k in sorted(groups) if k[0] == acc])
        totals += g[rng.integers(len(g), size=(len(totals), len(g)))].sum(1)
    rates = totals[:, 1:]/totals[:, :1]
    result = dict(traces=len(groups))
    for col, field in enumerate(("mean", "fraction_over4", "fraction_over8")):
        result[field] = np.percentile(rates[:, col], [2.5, 97.5]).tolist()
    return result


def _aggregate(scores, paired):
    if paired:
        return {g: summarize([r for r in scores if r["group"] == g]) for g in ("new", "repeat")}
    main = [r for r in scores if r["segment"] != EXCLUDED]
    separate = [r for r in scores if r["segment"] == EXCLUDED]
    if len(main) != 242 or len(separate) != 20:
        raise ValueError("Check comparison populations")
    by_scan = {s: summarize([r for r in main if r["scan"] == s]) for s in sorted(VOLUMES)}
    by_trace = {s: summarize([r for r in main if r["segment"] == s])
                for s in sorted({r["segment"] for r in main})}
    result = dict(cohort=summarize(main), separate=summarize(separate), by_scan=by_scan,
                  by_trace=by_trace, cluster_interval=_effect(main), strata={})
    for field in ("supported", "trusted", "check", "avoid", "unsupported"):
        a = np.concatenate([r["off"][r[field]] for r in main])
        b = np.concatenate([r["new"][r[field]] for r in main])
        result["strata"][field] = dict(off=summary(a, a), proposal=summary(b, a))
    return result


def _target(data, key, case, cache, paired):
    scan, sid, labels, base, off, _, group = case
    if paired:
        fields = evaluation_arrays(cache, group)
        return fields[key+"_ref"].astype(float), {}
    path = "data/"+key+"/fill.tifxyz/"
    support = tifffile.imread(member(data, path+"inpaint_support.tif"))
    trust = tifffile.imread(member(data, path+"inpaint_trust.tif"))
    if support.shape != labels.shape or trust.shape != labels.shape:
        raise ValueError("Unexpected trust mask shape")
    ref = grid(data, "data/seg/"+scan+"/"+sid+"/unpunched.tifxyz")
    target = np.where((ref >= 0.).all(-1, keepdims=True), ref, np.nan)
    return target, dict(supported=support == 1, unsupported=support != 1, trusted=trust == 1,
                        check=trust == 2, avoid=trust == 3)


def score(cache, out, paired):
    source = revision()
    cases = read_cases(cache, False, paired)
    saved = {}
    for key, case in cases.items():
        path = out/(key.replace("/", "-")+".npz")
        saved[key] = read_saved(path, key, case, source)
    scores = {name: [] for name in POLICIES}
    records = {}
    with tarfile.open(fileobj=read_public(cache, TRUST, False), mode="r:gz") as data:
        for key, case in cases.items():
            scan, sid, labels, base, off, _, group = case
            mask = labels > 0
            results, info = saved[key]
            target, strata = _target(data, key, case, cache, paired)
            reference = errors(target, off, mask)
            entry = records[key] = dict(group=group, segment=sid, scan=scan, original=info["original"],
                                        fill=info["fill"], process_s=info["process_s"], methods={})
            for name in POLICIES:
                x = results[name]
                rec = info["methods"][name]
                rows = rec["decisions"]
                estimate = errors(target, x, mask)
                if not np.isfinite(reference+estimate).all():
                    raise ValueError("Missing target")
                change = (x[mask] != off[mask]).any(-1)
                result = dict(status=dict(Counter(r["status"] for r in rows)),
                              digest=rec["digest"], omitted=rec["fallback"],
                              measured=sha256(encode(rows)).hexdigest(), moved=int(change.sum()),
                              max_shift=max((r["max_shift"] for r in rows if r["status"] == "refined"),
                                            default=0.), gaps={})
                entry["methods"][name] = result
                for h in range(1, int(labels.max())+1):
                    sub = labels[mask] == h
                    a, b = reference[sub], estimate[sub]
                    detail = {k: v[mask][sub] for k, v in strata.items()}
                    scores[name].append(dict(scan=scan, segment=sid, group=group, hole=h,
                                             changed=bool(change[sub].any()), off=a, new=b, **detail))
                    result["gaps"][str(h)] = dict(n=len(a), moved=int(change[sub].sum()),
                                                  mae=[float(a.mean()), float(b.mean())],
                                                  over4=[int((u > 4).sum()) for u in (a, b)],
                                                  over8=[int((u > 8).sum()) for u in (a, b)],
                                                  new4=int(((a <= 4) & (b > 4)).sum()),
                                                  new8=int(((a <= 8) & (b > 8)).sum()))
    result = dict(sources=source, records=records,
                  results={k: _aggregate(v, paired) for k, v in scores.items()})
    with (out/"results.json").open("xb") as file:
        file.write(encode(result))
    return result["results"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--ct-cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--paired", action="store_true", help="use 38 paired PHerc.9B gaps")
    parser.add_argument("--first", type=int, default=0)
    parser.add_argument("--step", type=int, default=1)
    args = parser.parse_args()
    if args.phase == "predict":
        if not 0 <= args.first < args.step:
            parser.error("Use zero-based first less than step")
        predict(args.cache, args.ct_cache or args.cache, args.out, args.fetch, args.paired,
                args.first, args.step)
    else:
        results = score(args.cache, args.out, args.paired)
        for k, v in results.items():
            for field in (("new", "repeat") if args.paired else ("cohort", "separate")):
                s = v[field]
                a, b = s["off"], s["proposal"]
                print(k, field, s["holes"], s["changed"], s["improved"], s["worse"],
                      round(a["mean"], 4), round(b["mean"], 4), a["over4"], b["over4"],
                      a["over8"], b["over8"], b["new4"], b["new8"])


if __name__ == "__main__":
    main()
