"""Search all other available traces on each acquisition, excluding every punched point.

The independent unit is no larger than a source trace. Several traces are
used in more than one run, and the 9B data share sources with overlap_trial.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import tarfile
import time

import numpy as np
import tifffile

from scroll_layers.overlap import Donor, refine
from .overlap_inputs import TRUST, grid, member, read_public
from .overlap_trial import digest, encode, errors, sources, summary


def versions():
    return dict(sources(), **{"bench/overlap_pool.py": sha256(Path(__file__).read_bytes()).hexdigest()})


def runs(tar):
    prefix = "vc-inpaint-trust-heldout-2026-12/"
    for name in sorted(tar.getnames()):
        if not (name.startswith(prefix+"data/runs") and name.endswith("/holes.npy")):
            continue
        _, group, scan, sid, _ = name[len(prefix):].split("/")
        suffix = group+"/"+scan+"/"+sid
        mask = np.load(member(tar, "data/"+suffix+"/holes.npy"), allow_pickle=False)
        if mask.ndim != 2 or mask.dtype.kind not in "ui" or mask.max() > 200:
            raise ValueError("Check published hole labels")
        yield suffix, scan, sid, mask


def inputs(tar):
    donors, pitches, experiments = {}, {}, {}
    for key, scan, sid, labels in runs(tar):
        src = "data/"+key+"/punched.tifxyz"
        pitch = 1./np.asarray(json.load(member(tar, src+"/meta.json"))["scale"])
        if not np.allclose(pitch, pitches.get(scan, pitch[0]), atol=.01, rtol=0.):
            raise ValueError("Mismatched scan scales")
        pitches[scan] = float(pitch[0])
        base = grid(tar, src)
        if not (base[labels > 0] == -1.).all():
            raise ValueError("An input includes a punched vertex")
        union = donors.setdefault(scan, {})
        if sid not in union:
            union[sid] = base.copy()
        else:
            p = union[sid]
            if p.shape != base.shape:
                raise ValueError("Different source shapes")
            known = (p >= 0.).all(-1) & (base >= 0.).all(-1)
            if not np.array_equal(p[known], base[known]):
                raise ValueError("Different versions of the same trace")
            p[(base < 0.).any(-1)] = -1.
        if not labels.any():
            continue
        fill_dir = "data/"+key+"/fill.tifxyz"
        raw = grid(tar, fill_dir)
        flags = tifffile.imread(member(tar, fill_dir+"/mask.tif"))
        removed = labels > 0
        if not ((raw[removed] >= 0.).all() and (flags[removed] > 0).all()):
            raise ValueError("Baseline omitted a removed position")
        # No natural gaps or unrelated baseline edits enter the comparison.
        sent = np.where(removed[..., None], raw, base)
        experiments[key] = (scan, sid, labels, base, sent)
    if len(experiments) != 28 or sum(len(group) for group in donors.values()) != 21:
        raise ValueError("Unexpected public trace set")
    return donors, pitches, experiments


def predict(cache, out, fetch=False):
    with tarfile.open(fileobj=read_public(cache, TRUST, fetch), mode="r:gz") as source:
        donors, pitches, experiments = inputs(source)
    out.mkdir(exist_ok=True, parents=True)
    root = out/"pool"
    root.mkdir()
    rec = {}
    for scan, charts in sorted(donors.items()):
        index = {k: Donor(p) for k, p in charts.items()}
        for key, (acc, sid, labels, base, sent) in experiments.items():
            if scan != acc:
                continue
            candidates = sorted(set(charts)-{sid})
            t = time.process_time()
            grid_out, _, notes = refine(base, sent, [index[q] for q in candidates], pitch=pitches[scan])
            elapsed = time.process_time()-t
            known = labels == 0
            if not np.array_equal(grid_out[known], base[known]):
                raise ValueError("Moved an original position")
            skip = (grid_out[..., 0] < 0) & ~known
            # If a punched disc reaches unfilled material, score the supplied baseline there.
            grid_out[skip] = sent[skip]
            if not np.isfinite(grid_out).all() or (grid_out[~known] < 0).any():
                raise ValueError("Invalid proposal")
            name = key.replace("/", "-")
            with (root/(name+".npy")).open("xb") as file:
                np.save(file, grid_out, allow_pickle=False)
            choices = []
            for item in notes:
                if item["status"] == "refined":
                    choices.append(dict(item, donor_id=candidates[item["donor"]]))
            rec[key] = dict(donors=candidates, original=digest(base), fill=digest(sent),
                            proposal=digest(grid_out), process_s=elapsed, decisions=choices,
                            status=dict(Counter(r["status"] for r in notes)),
                            restored_fallback=int(skip.sum()))
    info = dict(sources=versions(), proposals=rec, pitch=pitches,
                donors={k: {s: digest(a) for s, a in v.items()} for k, v in donors.items()})
    with (out/"pool.json").open("xb") as file:
        file.write(encode(info))
    return info


def summarize(rows):
    a = np.hstack([r["off"] for r in rows])
    b = np.hstack([r["new"] for r in rows])
    delta = np.asarray([r["new"].mean()-r["off"].mean() for r in rows])
    return dict(off=summary(a, a), proposal=summary(b, a), holes=len(rows),
                changed=sum(r["changed"] for r in rows), improved=int((delta < 0.).sum()),
                worse=int((delta > 0.).sum()), same=int((delta == 0.).sum()))


def score(cache, out):
    info = json.loads((out/"pool.json").read_bytes())
    rec = info["proposals"]
    if info["sources"] != versions():
        raise ValueError("Different source version")
    records, scores = {}, []
    with tarfile.open(fileobj=read_public(cache, TRUST, False), mode="r:gz") as tar:
        donors, pitch, inputs_by_key = inputs(tar)
        if (inputs_by_key.keys() != rec.keys() or pitch != info["pitch"] or
                info["donors"] != {k: {s: digest(a) for s, a in v.items()} for k, v in donors.items()}):
            raise ValueError("Different study inputs")
        proposals = {}
        for key, (scan, sid, labels, base, sent) in inputs_by_key.items():
            path = out/"pool"/(key.replace("/", "-")+".npy")
            p = np.load(path, allow_pickle=False)
            if (rec[key]["original"] != digest(base) or rec[key]["fill"] != digest(sent) or
                    rec[key]["proposal"] != digest(p) or p.shape != sent.shape or p.dtype != sent.dtype
                    or not np.array_equal(p[labels == 0], base[labels == 0])):
                raise ValueError("Different pool prediction")
            proposals[key] = p

        for key, (scan, sid, labels, base, sent) in inputs_by_key.items():
            ref = grid(tar, "data/seg/"+scan+"/"+sid+"/unpunched.tifxyz")
            q = proposals[key]
            changed = (q != sent).any(-1)
            mask = labels > 0
            target = np.where((ref >= 0.).all(-1, keepdims=True), ref, np.nan)
            a, b = errors(target, sent, mask), errors(target, q, mask)
            if not np.isfinite(a+b).all():
                raise ValueError("Incomplete reference")
            for h in range(1, int(labels.max())+1):
                sub = labels[mask] == h
                record = dict(scan=scan, segment=sid, run=key.split("/")[0], hole=h,
                              changed=bool(changed[mask][sub].any()))
                name = key+"/"+str(h)
                scores.append(dict(**record, off=a[sub], new=b[sub]))
                records[name] = dict(**record, off=summary(a[sub], a[sub]), proposal=summary(b[sub], a[sub]))
    # This trace was isolated by the authors for poor alignment. Preserve it as a separate stress test.
    gated = [r for r in scores if r["segment"] != "20260928183143"]
    excluded = [r for r in scores if r["segment"] == "20260928183143"]
    if len(gated) != 242 or len(excluded) != 20:
        raise ValueError("Check public cohorts")
    table = {s: summarize([r for r in gated if r["scan"] == s]) for s in sorted(donors)}
    summary_table = dict(cohort=summarize(gated), by_scan=table, separate=summarize(excluded),
                         complete=summarize(scores))
    with (out/"pool-results.json").open("xb") as file:
        file.write(encode(dict(**info, holes=records, results=summary_table)))
    return summary_table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.phase == "predict":
        print("Predicted", len(predict(args.cache, args.out, args.fetch)["proposals"]), "runs")
    else:
        results = score(args.cache, args.out)
        for k, v in list(results["by_scan"].items())+[("cohort", results["cohort"]),
                                                      ("separate", results["separate"])]:
            p, q = v["off"], v["proposal"]
            print(k, v["holes"], v["changed"], v["improved"], v["worse"],
                  round(p["mean"], 4), round(q["mean"], 4), p["over4"], q["over4"],
                  p["over8"], q["over8"], q["new4"], q["new8"])


if __name__ == "__main__":
    main()
