"""Evaluate the optional fill-free transfer and propose patches on original scans.

The artificial gaps have known answers. The naturally missing areas can
only demonstrate coverage, format compatibility and reviewability.
"""
import argparse
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
import io
import json
from pathlib import Path
import tarfile

import numpy as np

from scroll_layers.cli import main as cli
from scroll_layers.gap_donor import propose
from scroll_layers.overlap import Donor
from scroll_layers.tifxyz import read_tifxyz, write_tifxyz
from .overlap_inputs import (PITCH, TRUST, evaluation_arrays, grid, member,
                             read_public, windows)
from .overlap_trial import ROOT, digest, encode, errors, sources, summary


def versions():
    names = ("scroll_layers/gap_donor.py", "scroll_layers/overlap_cli.py",
             "bench/donor_gaps.py")
    return dict(sources(), **{f: sha256((ROOT/f).read_bytes()).hexdigest() for f in names})


def predict(cache, out, fetch):
    cases, donors = windows(cache, fetch)
    index = {k: Donor(p) for k, p in donors.items()}
    path = out/"direct"
    path.mkdir(parents=True)
    records = {}
    for key, (group, sid, donor, original, _, mask) in sorted(cases.items()):
        q, ok, notes = propose(original, [index[donor]], pitch=PITCH)
        if len(notes) != 1 or not np.array_equal(q[~mask], original[~mask]):
            raise ValueError("Check original and gap")
        if notes[0]["status"] == "refined":
            if not ok.all():
                raise ValueError("Partially accepted gap")
        elif not np.array_equal(q, original):
            raise ValueError("Returned an unsupported proposal")
        with (path/(key+".npy")).open("xb") as file:
            np.save(file, q, allow_pickle=False)
        records[key] = dict(group=group, source=sid, donor=donor, original=digest(original),
                            proposal=digest(q), decision=notes[0])
    result = dict(sources=versions(), records=records,
                  donors={k: digest(v) for k, v in donors.items()})
    with (out/"direct.json").open("xb") as file:
        file.write(encode(result))


def score(cache, out):
    study = json.loads((out/"direct.json").read_bytes())
    cases, donors = windows(cache, False)
    if (study["sources"] != versions() or set(study["records"]) != set(cases) or
            study["donors"] != {k: digest(v) for k, v in donors.items()}):
        raise ValueError("Prediction inputs changed")
    result = dict(sources=study["sources"], groups={}, records={})
    for group in ("new", "repeat"):
        data = evaluation_arrays(cache, group)
        base, estimates = [], []
        count, total, improvements = 0, 0, 0
        for key, (kind, sid, donor, original, off, mask) in sorted(cases.items()):
            if group != kind:
                continue
            count += 1
            total += int(mask.sum())
            rec = study["records"][key]
            q = np.load(out/"direct"/(key+".npy"), allow_pickle=False)
            if (rec["source"] != sid or rec["donor"] != donor or rec["group"] != group or
                    rec["proposal"] != digest(q) or rec["original"] != digest(original)
                    or not np.array_equal(q[~mask], original[~mask])):
                raise ValueError("Saved proposal changed")
            row = result["records"][key] = dict(rec)
            if rec["decision"]["status"] != "refined":
                if not np.array_equal(q, original):
                    raise ValueError("Unknown rejection")
                continue
            ref = data[key+"_ref"]
            a = errors(ref, off, mask)
            b = errors(ref, q, mask)
            base.append(a)
            estimates.append(b)
            improvements += int(b.mean() < a.mean())
            row.update(inpaint=summary(a, a), direct=summary(b, a))
        stats = dict(gaps=count, total=total, accepted=len(base), better=improvements)
        if base:
            a, b = np.concatenate(base), np.concatenate(estimates)
            stats.update(inpaint=summary(a, a), direct=summary(b, a))
        result["groups"][group] = stats
    return result


def unpunched(cache, fetch):
    """The pinned unpunched TIFXYZ files use coordinate sentinels only."""
    groups = {}
    prefix = "vc-inpaint-trust-heldout-2026-12/"
    with tarfile.open(fileobj=read_public(cache, TRUST, fetch), mode="r:gz") as source:
        names = set(source.getnames())
        for name in sorted(names):
            if not (name.startswith(prefix+"data/seg/") and
                    name.endswith("/unpunched.tifxyz/meta.json")):
                continue
            rel = name[len(prefix):]
            _, _, scan, sid, _, _ = rel.split("/")
            if not scan.isalnum() or not sid.isdigit() or name[:-9]+"mask.tif" in names:
                raise ValueError("Unexpected trace format")
            meta = json.load(member(source, rel))
            step = 1./np.asarray(meta["scale"], dtype=float)
            pitch = PITCH if scan == "PHerc0009B" else 20.
            if not np.allclose(step, pitch, atol=.01, rtol=0.):
                raise ValueError("Scale mismatch")
            groups.setdefault(scan, {})[sid] = (pitch, grid(source, rel.rsplit("/", 1)[0]))
    if sum(map(len, groups.values())) != 21:
        raise ValueError("Check public input count")
    return groups


def natural(cache, out, fetch):
    """Exercise disk interchange on every source trace, including abstentions."""
    path = out/"natural"
    path.mkdir(parents=True)
    result = dict(sources=versions(), scans={})
    for scan, charts in unpunched(cache, fetch).items():
        root = path/scan
        for sid, (pitch, p) in charts.items():
            write_tifxyz(root/sid, p, (p >= 0).all(-1), pitch=(pitch, pitch))
        stats = result["scans"][scan] = dict(sources={}, gaps=0, accepted=0, added=0, known=0)
        for sid, (pitch, p) in charts.items():
            dest = root/("review-"+sid)
            candidates = sorted(set(charts)-{sid})
            argv = ["transfer", "--original", str(root/sid), "--out", str(dest)]
            for donor in candidates:
                argv += ["--donor", str(root/donor)]
            if scan == "PHerc0009B":
                argv += ["--voxel-um", "9.604"]
            with redirect_stdout(io.StringIO()):
                code = cli(argv)
            report = json.loads((dest/"report.json").read_bytes())
            known = (p >= 0.).all(-1)
            accepted = report["updated_gaps"]
            added = report["changed"]
            if report["original_sha256"] != digest(p) or report["original_points"] != known.sum():
                raise ValueError("Original changed")
            if code == 0 and accepted:
                q, valid, info = read_tifxyz(dest/"surface.tifxyz")
                if (not np.array_equal(q[known], p[known]) or
                        (valid & ~known).sum() != added or info["proposal"] != report):
                    raise ValueError("Invalid returned surface")
                doc = json.loads((dest/"inspect.json").read_bytes())
                pts = doc["collections"]["1"]["points"]
                if len(pts) != len(report["review"]) or len(pts) != accepted:
                    raise ValueError("Review queue incomplete")
                for i, site in enumerate(report["review"], 1):
                    y, x = site["row"], site["col"]
                    if known[y, x] or not valid[y, x] or pts[str(i)]["p"] != q[y, x].tolist():
                        raise ValueError("Marker outside proposal")
            elif code == 3 and not accepted and not added and len(list(dest.iterdir())) == 1:
                q = p
            else:
                raise ValueError("Unexpected CLI outcome")
            decisions = report["decisions"]
            choices = [dict(d, donor_id=candidates[d["donor"]])
                       for d in decisions if d["status"] == "refined"]
            stats["sources"][sid] = dict(original=digest(p), proposed=digest(q),
                                         known=int(known.sum()), added=added, choices=choices,
                                         counts=dict(Counter(d["status"] for d in decisions)))
            stats["gaps"] += len(decisions)
            stats["accepted"] += accepted
            stats["added"] += added
            stats["known"] += int(known.sum())
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("predict", "score", "natural"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.step == "predict":
        predict(args.cache, args.out, args.fetch)
        return
    if args.step == "score":
        result = score(args.cache, args.out)
        counts = result["groups"]
    else:
        result = natural(args.cache, args.out, args.fetch)
        counts = {k: {n: v for n, v in tab.items() if n != "sources"}
                  for k, tab in result["scans"].items()}
    with (args.out/(args.step+"-results.json")).open("xb") as file:
        file.write(encode(result))
    print(json.dumps(counts, allow_nan=False))


if __name__ == "__main__":
    main()
