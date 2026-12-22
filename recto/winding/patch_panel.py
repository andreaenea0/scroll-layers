# SPDX-License-Identifier: MIT
"""Run the oriented-mark benchmark with only marks, raw CT and the frozen reader."""

import argparse
import json
from pathlib import Path
from .disk_ct import volume
from .ink_signs import VOLUMES, COUNTS
from .patch_reader import produce
from .sign_fields import sample_patch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("marks", type=Path, help="Local folder with six marks-*.json files")
    parser.add_argument("output", type=Path, help="Dedicated folder for this benchmark")
    parser.add_argument("--ct-cache", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--canvas", nargs="+", type=int, choices=range(1, 7),
                        default=list(range(1, 7)))
    args = parser.parse_args()
    from .ink_argus import reader

    read = reader(args.weights, fetch=args.fetch, threads=args.threads)
    for i in args.canvas:
        record = json.loads((args.marks / f"marks-{i}.json").read_bytes())
        marks = record["marks"]
        if set(record) != {"scan", "marks"} or len(marks) != COUNTS[i-1]:
            raise ValueError("Check mark count")
        for mark in marks:
            if set(mark) != {"center", "axes", "size"}:
                raise ValueError("Expected only the oriented mark")
        scan = record["scan"]
        source = VOLUMES[scan]
        vol = volume(scan, source[:14], args.ct_cache, args.fetch,
                     key=f"{scan}/volumes/{source}")
        produce(marks, args.output / str(i), lambda q: sample_patch(vol, q), read,
                ("curved", "plane", "minus4", "plus4"))


if __name__ == "__main__":
    main()
