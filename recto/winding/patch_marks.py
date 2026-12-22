# SPDX-License-Identifier: MIT
"""Simulate oriented marks on public signs. Keep only five local reference samples."""

import argparse
import json
from pathlib import Path
import numpy as np
from .ink_signs import Canvas


def marks(c):
    records = []
    step = np.array([[0, 0], [4, 0], [-4, 0], [0, 4], [0, -4]])
    for r in c.rows:
        low, high = np.reshape(r["box_yx"], (2, 2))
        center_yx = (low + high - 1) / 2
        p, _, ok = c.points(center_yx + step)
        if not ok.all():
            raise ValueError("Check central tangents")
        axes = (p[[1, 3]] - p[[2, 4]]) / 8
        if c.meta["flipped_top_bottom_for_display"]:
            axes[0] *= -1
        if c.meta["mirrored_for_display"]:
            axes[1] *= -1
        pitch = np.linalg.norm(axes, axis=1)
        size = (high - low) * pitch
        records.append(dict(center=p[0].tolist(), axes=(axes / pitch[:, None]).tolist(),
                            size=size.tolist()))
    return dict(scan=c.scroll, marks=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(exist_ok=False, parents=True)
    for i in range(1, 7):
        doc = marks(Canvas(args.cache, i, args.fetch))
        with (args.output / f"marks-{i}.json").open("x") as f:
            json.dump(doc, f, allow_nan=False)
        print(i, doc["scan"], len(doc["marks"]))


if __name__ == "__main__":
    main()
