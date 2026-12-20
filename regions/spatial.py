"""Spatial follow-up to the fourth guide study, using the same acquisitions."""
from pathlib import Path
import argparse

import numpy as np

from .fourth import SCANS, excluded, get, pinned, region
from .regions import ROOT, encode, sha


def select(mesh_cache, fetch=False):
    """Use only the coordinate files and the previously recorded exclusions."""
    manifest = pinned(ROOT/"fourth-sites.json", "registration")
    records, marks, references = {}, {}, {}
    for scan, group in manifest.items():
        used = excluded(scan) + [np.asarray(c["bbox_xyz"]) for c in group["chosen"].values()]
        found = 0
        # The catalog has a pre-existing, hash-based order. Reuse only the
        # sources with verified digests, in that order. Exhaust each new
        # round before taking a second crop on the same segment.
        paths = []
        for url in group["catalog"]:
            key = url.split("/")[-2]
            spec = group["sources"].get(key, {})
            if "sha256" in spec:
                if spec["path"] != url:
                    raise ValueError("Source path mismatch")
                paths.append((key, spec))
        exhausted = set()
        for cycle in range(8):
            before = found
            for key, spec in paths:
                if key in exhausted:
                    continue
                xyz, valid, _ = get(scan, spec["path"], mesh_cache, spec["sizes"],
                                    fetch, spec["sha256"])
                result = region(scan, key, xyz, valid, group["shape"], used)
                if result is None:
                    exhausted.add(key)
                    continue
                record, grid, _, prompts = result
                used.append(np.asarray(record["bbox_xyz"]))
                found += 1
                case = f"{scan}-B{found}"
                records[case] = dict(record, cycle=cycle)
                marks[case] = prompts
                references[case] = grid.copy()
                if found == 8:
                    break
            if found == before or found == 8:
                break
        if found != 8:
            raise ValueError(f"{scan} yielded {found} regions")
    if len(references) != len(SCANS)*8:
        raise ValueError("Missing regions")
    return records, marks, references


def prepare(mesh_cache, out, fetch=False):
    records, marks, _ = select(mesh_cache, fetch)
    out.mkdir(exist_ok=True, parents=True)
    for name, entries in (("sites", records), ("marks", marks)):
        raw = encode(entries)
        path = out/(name+".json")
        if not path.exists():
            with path.open("xb") as file:
                file.write(raw)
        if path.read_bytes() != raw:
            raise ValueError("Different geometry at "+str(path))
        print(name, len(entries), sha(raw))
    for scan in SCANS:
        rr = [v for k, v in records.items() if k.startswith(scan+"-")]
        print(scan, len({r["source"] for r in rr}), sum(r["area_cm2"] for r in rr))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meshes", type=Path, default=Path("cache/mesh"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    prepare(args.meshes, args.out, args.fetch)
