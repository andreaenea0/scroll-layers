"""Report unmasked repair proposals on every chart in the overlap cohort."""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from scroll_layers._geometry import quadrilaterals
from scroll_layers.gap_donor import propose
from scroll_layers.overlap import Donor
from .overlap_trial import ROOT, digest, encode
from .paired_inputs import inputs, MANIFEST


def measure(meshes, pairs):
    records, totals = {}, {}
    for scan, first, second in pairs:
        key = scan+"/"+first
        old = meshes[key]
        known = (old >= 0.).all(-1)
        donor = scan+"/"+second
        q, valid, decisions = propose(old, [Donor(meshes[donor])], pitch=20.)
        if not valid[known].all() or not np.array_equal(q[known], old[known]):
            raise ValueError(f"Original moved on {key}")
        gained = int((valid & ~known).sum())
        added = int((quadrilaterals(valid) & ~quadrilaterals(known)).sum())
        accepted = [d for d in decisions if d["status"] == "refined"]
        if sum(d["vertices"] for d in accepted) != gained:
            raise ValueError(f"Check additions on {key}")
        status = Counter(d["status"] for d in decisions)
        result = dict(known=int(known.sum()), gained=gained, new_faces=added, targets=1,
                      active=int(bool(gained)), accepted=len(accepted), gaps=len(decisions))
        totals.setdefault(scan, Counter()).update(result)
        records[key] = dict(donor=donor, **result, decisions=status,
                            proposals=accepted, output=digest(q))
    return dict(manifest=MANIFEST, counts=totals, records=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    report = measure(*inputs(args.cache, args.fetch))
    sources = ("bench/paired_natural.py", "bench/paired_inputs.py",
               "scroll_layers/gap_donor.py", "scroll_layers/overlap.py",
               "scroll_layers/_projection.py", "scroll_layers/holes.py",
               "scroll_layers/_patch.py", "scroll_layers/tifxyz.py")
    report["sources"] = {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in sources}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("xb") as file:
        file.write(encode(report))
    for scan, counts in sorted(report["counts"].items()):
        print(scan, dict(counts))


if __name__ == "__main__":
    main()
