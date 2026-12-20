"""Replay the natural-hole inventory on the original PHerc. 814 charts."""

import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

import numpy as np

from recto.flow.mend import mend, reader
from recto.winding.data import source_file
from scroll_layers.tifxyz import read_tifxyz

TABLE = Path(__file__).resolve().parents[1] / "evidence" / "mend.csv"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    read, volume = reader("PHerc0814-20250804134230", args.cache, args.fetch)
    if (
        hashlib.sha256(TABLE.read_bytes()).hexdigest()
        != "def0607fc1faaf0bd7b8301116d97d0c436f5b7c54fcba56f2b6857104fb8586"
    ):
        raise ValueError("Check pinned inventory")
    with TABLE.open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        path = row["surface"]
        for file in ("meta.json", "x.tif", "y.tif", "z.tif"):
            source_file(path + "/" + file, args.cache, args.fetch)
        if (args.cache / path / "mask.tif").exists():
            raise ValueError("Unexpected extra mask")
        xyz, m, _ = read_tifxyz(args.cache / path)
        p, keep, reports = mend(xyz, m, read)
        if not np.array_equal(p[m], xyz[m]) or not keep[m].all():
            raise ValueError("Changed observation")
        reasons = Counter(r["status"] for r in reports)
        control = sum(
            r["vertices"]
            for r in reports
            if r.get("control")
            and r["control"]["extreme_edges"] == 0
            and r["control"]["collapsed_or_reversed"] == 0
        )
        values = [
            int(m.sum()),
            len(reports),
            reasons["proposed"],
            int((keep & ~m).sum()),
            reasons["incomplete rim"],
            reasons["distorted grid"],
            sum(r["vertices"] for r in reports),
            control,
        ]
        if list(map(str, values)) != list(row.values())[1:-1]:
            raise ValueError("Coverage changed for " + path)
        same = hashlib.sha256(p.astype("<f4").tobytes()).hexdigest() == row["proposal_sha256"]
        print(path, "counts match", "XYZ matches" if same else "check numerical differences")


if __name__ == "__main__":
    main()
