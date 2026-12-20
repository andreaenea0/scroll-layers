"""Exploratory support-weighted updates on saved strict predictions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import tarfile
import time

import numpy as np
import tifffile

from scroll_layers.balance import balance
from .overlap_inputs import TRUST, member, read_public
from .overlap_trial import ROOT, digest, encode, errors
from .refit_trial import (_aggregate, _target, _validate, read_cases, read_saved,
                          revision, volume)


def sources():
    names = ("scroll_layers/balance.py", "bench/balance_trial.py")
    return dict(revision(), **{f: sha256((ROOT/f).read_bytes()).hexdigest() for f in names})


def _read(path, case, source):
    scan, sid, labels, base, off, _, _ = case
    with np.load(path, allow_pickle=False) as data:
        info = json.loads(str(data["record"]))
        if (info["sources"] != source or info["original"] != digest(base)
                or info["fill"] != digest(off)):
            raise ValueError("Check input version")
        q = data["xyz"]
        _validate(q, off, labels > 0, info["digest"])
        return q, info


def predict(cache, ct, study, out, fetch):
    source = sources()
    old = revision()
    out.mkdir(parents=True, exist_ok=True)
    scans = {}
    with tarfile.open(fileobj=read_public(cache, TRUST, False), mode="r:gz") as data:
        for key, case in sorted(read_cases(cache, False, False).items()):
            path = out/(key.replace("/", "-")+".npz")
            if path.exists():
                _read(path, case, source)
                continue
            acc, sid, labels, base, off, pitch, _ = case
            support = tifffile.imread(member(data, "data/"+key+"/fill.tifxyz/inpaint_support.tif"))
            if acc not in scans:
                scans[acc] = volume(acc, ct, fetch)[0]
            grids, rec = read_saved(study/path.name, key, case, old)
            before = grids["strict"]
            previous = rec["methods"]["strict"]
            if previous["fallback"]:
                raise ValueError("This diagnostic needs complete baseline results")
            prior = (before, (before >= 0.).all(-1), previous["decisions"])
            start = time.process_time()
            q, valid, rows = balance(scans[acc], base, off, prior, support, pitch=pitch)
            elapsed = time.process_time()-start
            if (not valid[labels > 0].all() or
                    not np.array_equal(q[labels == 0], base[labels == 0])):
                raise ValueError("Check support-adjusted coordinates")
            note = dict(sources=source, key=key, original=digest(base), fill=digest(off),
                        strict=digest(before), digest=digest(q), process_s=elapsed, decisions=rows,
                        support=sha256(support.tobytes()).hexdigest())
            temp = path.with_suffix(".tmp")
            with temp.open("wb") as file:
                np.savez_compressed(file, xyz=q, record=encode(note).decode())
            temp.replace(path)
            _read(path, case, source)


def score(cache, study, out):
    cases = read_cases(cache, False, False)
    source = sources()
    rows, records = [], {}
    saved = {k: _read(out/(k.replace("/", "-")+".npz"), c, source) for k, c in cases.items()}
    old = json.loads((study/"results.json").read_bytes())
    if old["sources"] != revision():
        raise ValueError("Changed original CT study")
    with tarfile.open(fileobj=read_public(cache, TRUST, False), mode="r:gz") as data:
        for key, case in cases.items():
            acc, sid, labels, base, off, pitch, _ = case
            q, info = saved[key]
            if info["key"] != key or info["strict"] != old["records"][key]["methods"]["strict"]["digest"]:
                raise ValueError("Check strict trial")
            ref, strata = _target(data, key, case, cache, False)
            mask = labels > 0
            moved = (q[mask] != off[mask]).any(-1)
            err = errors(ref, q, mask)
            baseline = errors(ref, off, mask)
            if not np.isfinite(baseline+err).all():
                raise ValueError("Check reference positions")
            entry = records[key] = dict(digest=info["digest"], strict=info["strict"],
                                        process_s=info["process_s"], support=info["support"],
                                        decisions=sha256(encode(info["decisions"])).hexdigest(),
                                        scan=acc, segment=sid, moved=int(moved.sum()), holes={})
            for h in range(1, int(labels.max())+1):
                sub = labels[mask] == h
                a, b = baseline[sub], err[sub]
                detail = {k: v[mask][sub] for k, v in strata.items()}
                rows.append(dict(scan=acc, segment=sid, hole=h, changed=bool(moved[sub].any()),
                                 off=a, new=b, **detail))
                entry["holes"][str(h)] = dict(moved=int(moved[sub].sum()), mae=float(b.mean()),
                                             over4=int((b > 4).sum()), over8=int((b > 8).sum()),
                                             new4=int(((a <= 4) & (b > 4)).sum()),
                                             new8=int(((a <= 8) & (b > 8)).sum()))
    result = dict(sources=source, records=records, results=_aggregate(rows, False))
    with (out/"results.json").open("xb") as file:
        file.write(encode(result))
    return result["results"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--ct-cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.phase == "predict":
        predict(args.cache, args.ct_cache or args.cache, args.study, args.out, args.fetch)
    else:
        results = score(args.cache, args.study, args.out)
        for k in ("cohort", "separate"):
            s = results[k]
            a, b = s["off"], s["proposal"]
            print(k, s["holes"], s["changed"], s["improved"], s["worse"],
                  round(a["mean"], 4), round(b["mean"], 4), a["over4"], b["over4"],
                  a["over8"], b["over8"], b["new4"], b["new8"])


if __name__ == "__main__":
    main()
