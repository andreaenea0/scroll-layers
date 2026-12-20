"""Exploratory change of the starting fill after the native trial was scored."""
import argparse
from hashlib import sha256
from pathlib import Path
import time

import numpy as np

from scroll_layers._patch import _extend
from scroll_layers.overlap import Donor, refine
from scroll_layers.refit import _joint
from scroll_layers.scan import NativeScan
from .overlap_trial import ROOT, digest, encode, errors, summary
from .paired_inputs import hole, inputs
from .paired_trial import SITES, UM, load_blind, version, volume
from .paired_verify import published

NAMES = ("smooth", "strict", "compact", "donor", "joint")


def predict(args):
    sites, blank = load_blind(args.study)
    expected, _ = published()
    scans = {}
    last = None
    args.out.mkdir(parents=True)
    for k, row in sorted(sites.items()):
        sl, missing = hole(row)
        p = blank[row["source"]][sl].copy()
        if row["donor"] != last:
            last = row["donor"]
            donor = Donor(blank[last])
        s = row["scan"]
        if s not in scans:
            scans[s] = NativeScan(volume(s), args.ct, fetch=args.fetch)
        start = time.process_time()
        guide = p.astype(float)
        guide[missing] = 0.
        _extend(guide, ~missing, missing)
        guide = guide.astype("<f4")
        # No native Inpaint coordinates are read. Check the geometric control.
        if digest(guide) != expected[k][1]:
            raise ValueError(f"Different smooth initial surface at {k}")
        trial = _joint(scans[s], p, guide, 20., UM, (0, 2))
        d, valid, rd = refine(p, guide, [donor], pitch=20.)
        if not valid.all() or len(rd) != 1:
            raise ValueError("Check second trace proposal")
        a, z = trial[0][0], trial[2][0]
        h = d if rd[0]["status"] == "refined" else a
        elapsed = time.process_time()-start
        out = dict(smooth=guide, strict=a, compact=z, donor=d, joint=h)
        for q in out.values():
            if not np.array_equal(q[~missing], p[~missing]) or not (q >= 0.).all():
                raise ValueError("Check filled positions and original coordinates")
        with (args.out/(k+".npz")).open("xb") as f:
            np.savez_compressed(f, **out, elapsed=elapsed,
                                donor_ok=rd[0]["status"] == "refined")


def combine(data, label):
    keys = [k for k in sorted(data) if k.startswith(label)]
    result = {}
    for method in NAMES:
        e = np.hstack([data[t][method] for t in keys])
        b = np.hstack([data[t]["smooth"] for t in keys])
        delta = np.array([data[t][method].mean()-data[t]["smooth"].mean() for t in keys])
        result[method] = dict(summary(e, b), improved=int((delta < 0.).sum()),
                              worse=int((delta > 0.).sum()), same=int((delta == 0.).sum()))
    return dict(gaps=len(keys), methods=result)


def score(args):
    expected, _ = published()
    sites, blank = load_blind(args.study)
    grids, records = {}, {}
    for k, row in sorted(sites.items()):
        sl, missing = hole(row)
        p = blank[row["source"]][sl]
        with np.load(args.out/(k+".npz"), allow_pickle=False) as t:
            out = {m: t[m] for m in NAMES}
            use_donor = bool(t["donor_ok"])
            elapsed = float(t["elapsed"])
        if (digest(out["smooth"]) != expected[k][1] or
                not np.array_equal(out["joint"], out["donor" if use_donor else "strict"])):
            raise ValueError(f"Check seed and combination at {k}")
        for q in out.values():
            if (q.dtype != p.dtype or q.shape != p.shape or not np.isfinite(q).all() or
                    not np.array_equal(q[~missing], p[~missing]) or (q < 0.).any()):
                raise ValueError(f"Check geometry at {k}")
        grids[k] = out
        records[k] = dict(results={m: digest(q) for m, q in out.items()}, cpu=elapsed,
                          donor_selected=use_donor)
    meshes, _ = inputs(args.cache)
    scores = {}
    for k, row in sorted(sites.items()):
        sl, mask = hole(row)
        ref = meshes[row["source"]][sl]
        e = {m: errors(ref, q, mask) for m, q in grids[k].items()}
        records[k]["metrics"] = {m: summary(v, e["smooth"]) for m, v in e.items()}
        scores[k] = e
    groups = {s or "all": combine(scores, s) for s in ("", "PHerc0500P2", "PHerc0814")}
    script = "bench/paired_seed.py"
    files = {**version(), script: sha256((ROOT/script).read_bytes()).hexdigest()}
    with (args.out/"results.json").open("xb") as f:
        f.write(encode(dict(sites=SITES, records=records, scores=groups, sources=files)))
    for k, item in groups.items():
        for m, g in item["methods"].items():
            print(k, m, round(g["mean"], 5), g["over4"], g["over8"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--ct", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.phase == "predict":
        predict(args)
    else:
        score(args)


if __name__ == "__main__":
    main()
