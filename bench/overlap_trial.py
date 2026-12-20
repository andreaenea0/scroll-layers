"""Reproduce the masked-donor PHerc.9B study, including every deferred gap."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import time

import numpy as np

from scroll_layers.overlap import Donor, refine, _corners
from .overlap_inputs import ARCHIVES, PITCH, evaluation_arrays, windows

ROOT = Path(__file__).resolve().parents[1]
NUMERICAL = ["scroll_layers/overlap.py",
             "scroll_layers/_projection.py",
             "scroll_layers/_offset.py",
             "scroll_layers/_patch.py",
             "scroll_layers/holes.py",
             "bench/overlap_inputs.py",
             "bench/overlap_trial.py"]
METHODS = ("off", "rim", "direct", "transfer", "ours")


def sources():
    return {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in NUMERICAL}


def digest(grid):
    return sha256(grid.astype("<f4", copy=False).tobytes()).hexdigest()


def encode(info):
    return (json.dumps(info, sort_keys=True, indent=2, allow_nan=False)+"\n").encode()


def proposal(sid, donor, original, off, mask, index):
    start = time.process_time()
    q, ok, notes = refine(original, off, [index[donor]], pitch=PITCH)
    elapsed = time.process_time()-start
    if (len(notes) != 1 or not ok.all() or not np.array_equal(q[~mask], original[~mask])
            or not np.isfinite(q).all()):
        raise ValueError("Check geometry and original vertices")
    return q, dict(decision=notes[0], source=sid, donor=donor, original=digest(original),
                   fill=digest(off), proposal=digest(q), process_s=elapsed)


def predict(cache, out, fetch=False):
    cases, donors = windows(cache, fetch)
    out.mkdir(exist_ok=True, parents=True)
    root = out/"predictions"
    root.mkdir()
    t = time.process_time()
    index = {k: Donor(p) for k, p in donors.items()}
    build = time.process_time()-t
    records = {}
    for key, (group, sid, donor, original, off, mask) in sorted(cases.items()):
        q, info = proposal(sid, donor, original, off, mask, index)
        with (root/(key+".npy")).open("xb") as file:
            np.save(file, q, allow_pickle=False)
        records[key] = dict(group=group, **info)
    header = dict(sources=sources(), archives={k: v[1] for k, v in ARCHIVES.items()},
                  donors={k: digest(p) for k, p in donors.items()}, build_cpu_s=build,
                  records=records)
    with (out/"predictions.json").open("xb") as file:
        file.write(encode(header))
    return header


def errors(ref, estimate, mask):
    """Absolute normal error at the removed vertices, in the published XYZ frame."""
    r = ref.astype(float)
    n = np.cross(*np.gradient(r, axis=(0, 1)))
    lengths = np.linalg.norm(n, axis=2, keepdims=True)
    if (lengths[mask] <= 1.e-10).any():
        raise ValueError("Degenerate reference")
    n /= np.maximum(lengths, 1.e-10)
    return abs(np.sum((estimate-r)*n, axis=-1)[mask])


def geometry(off, candidate, mask):
    if not np.array_equal(candidate[~mask], off[~mask]):
        raise ValueError("Changed an original vertex")
    a = _corners(off.astype(float))
    b = _corners(candidate.astype(float))
    touched = mask[:-1, :-1] | mask[1:, :-1] | mask[:-1, 1:] | mask[1:, 1:]
    angles = np.degrees(np.arccos(np.clip(np.sum(a*b, axis=-1)[touched], -1., 1.)))
    return dict(max_rotation=float(angles.max()),
                max_move=float(np.linalg.norm(candidate.astype(float)-off, axis=2)[mask].max()))


def summary(error, base):
    if not np.isfinite(error).all() or len(error) != len(base):
        raise ValueError("Check error array")
    result = dict(mean=float(error.mean()), median=float(np.median(error)),
                  p95=float(np.percentile(error, 95)), maximum=float(error.max()), n=len(error))
    for k in (4, 8):
        result["over"+str(k)] = int((error > k).sum())
        result["new"+str(k)] = int(((error > k) & (base <= k)).sum())
        result["resolved"+str(k)] = int(((error <= k) & (base > k)).sum())
    return result


def pooled(scores, records, keys):
    result = {}
    initial = np.hstack([scores[k]["off"] for k in keys])
    for method in METHODS:
        v = np.hstack([scores[k][method] for k in keys])
        models = [records[k]["methods"][method] for k in keys]
        change = np.array([scores[k][method].mean()-scores[k]["off"].mean() for k in keys])
        result[method] = dict(**summary(v, initial), improved=int((change < 0.).sum()),
                              worse=int((change > 0.).sum()), same=int((change == 0.).sum()),
                              max_move=max(model["max_move"] for model in models),
                              max_rotation=max(model["max_rotation"] for model in models))
    return result


def score(cache, out):
    cases, donors = windows(cache, False)
    header = json.loads((out/"predictions.json").read_bytes())
    rec = header["records"]
    if (header["sources"] != sources() or rec.keys() != cases.keys() or
            header["archives"] != {k: v[1] for k, v in ARCHIVES.items()} or
            header["donors"] != {k: digest(p) for k, p in donors.items()}):
        raise ValueError("Different numerical inputs")
    all_grids = {}
    for k, (group, sid, donor, p, off, mask) in cases.items():
        note = rec[k]
        q = np.load(out/"predictions"/(k+".npy"), allow_pickle=False)
        if (note["source"] != sid or note["group"] != group or note["donor"] != donor or
                note["original"] != digest(p) or note["fill"] != digest(off) or
                q.dtype != np.dtype("<f4") or q.shape != p.shape or digest(q) != note["proposal"] or
                not np.array_equal(q[~mask], p[~mask]) or (q < 0).any()):
            raise ValueError("Different fill, donor or proposal")
        all_grids[k] = q

    # Compare only after verifying every proposal. Keep all fallbacks.
    scores = {}
    for k, q in all_grids.items():
        group, _, _, p, off, mask = cases[k]
        data = evaluation_arrays(cache, group)
        ref = data[k+"_ref"]
        if not np.array_equal(p[~mask], ref[~mask]) or not np.array_equal(mask, data[k+"_mask"]):
            raise ValueError("Original and held-out arrays disagree")
        models = {name: data[k+"_"+name] for name in METHODS[:-1]}
        models["ours"] = q
        scores[k] = e = {name: errors(ref, val, mask) for name, val in models.items()}
        rec[k]["methods"] = {name: dict(**summary(e[name], e["off"]), **geometry(off, val, mask))
                             for name, val in models.items()}
    header["groups"] = {g: pooled(scores, rec, [k for k in cases if cases[k][0] == g])
                        for g in ("new", "repeat")}
    with (out/"results.json").open("xb") as file:
        file.write(encode(header))
    return header


def example(cache, out, key, fetch=False, compare=None):
    """Run the actual TIFXYZ command on a published baseline and masked donor."""
    from scroll_layers.cli import main
    from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
    cases, donors = windows(cache, fetch)
    if key not in cases:
        raise ValueError("Unknown window")
    _, sid, donor, original, off, mask = cases[key]
    out.mkdir(parents=True)
    for name, p in (("original", original), ("fill", off), ("donor", donors[donor])):
        write_tifxyz(out/(name+".tifxyz"), p, (p >= 0.).all(-1), pitch=(PITCH, PITCH),
                     voxel_um=9.604)
    code = main(["transfer", "--original", str(out/"original.tifxyz"),
                 "--fill", str(out/"fill.tifxyz"), "--donor", str(out/"donor.tifxyz"),
                 "--out", str(out/"result"), "--voxel-um", "9.604"])
    if code not in (0, 3):
        raise ValueError("Command failed")
    if code == 0:
        q, valid, info = read_tifxyz(out/"result"/"surface.tifxyz")
        if not valid.all() or not np.array_equal(q[~mask], original[~mask]):
            raise ValueError("Check TIFXYZ output")
    else:
        q = off
    if compare is not None:
        stored = np.load(compare/"predictions"/(key+".npy"), allow_pickle=False)
        if not np.array_equal(stored, q):
            raise ValueError("The CLI and the experiment disagree")
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("predict", "score", "example"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache/inpaint"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--case", default="9R-01-r6")
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if args.phase == "predict":
        print("Predicted", len(predict(args.cache, args.out, args.fetch)["records"]), "windows")
    elif args.phase == "score":
        for name, table in score(args.cache, args.out)["groups"].items():
            for method, line in table.items():
                print(name, method, round(line["mean"], 4), line["over4"], line["over8"],
                      line["new4"], line["new8"], line["improved"], line["worse"])
    else:
        return example(args.cache, args.out, args.case, args.fetch, args.compare)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
