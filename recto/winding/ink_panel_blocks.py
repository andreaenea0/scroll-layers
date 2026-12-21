"""Descriptive within-block checks after the full three-panel evaluation."""

import argparse
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

from .ink_panels import PANEL, record


def local_check(known, labels, a, b, pitch):
    rows = []
    for r in range(0, len(known), pitch):
        for c in range(0, known.shape[1], pitch):
            cut = np.s_[r : r + pitch, c : c + pitch]
            use = known[cut]
            y = labels[cut][use]
            if len(y) < 256 or min(int(y.sum()), int((~y).sum())) < 32:
                continue

            def metrics(scores):
                f = scores[:, cut[0], cut[1]][:, use]
                return [
                    average_precision_score(y, f[0]),
                    np.mean(f[0, y] > 0.5 * (f[1, y] + f[2, y])),
                ]

            rows.append([len(y), *metrics(a), *metrics(b)])
    x = np.array(rows)
    return [
        int(len(x)),
        int(x[:, 0].sum()),
        *x[:, 1:].mean(0).tolist(),
        int((x[:, 3] > x[:, 1]).sum()),
        int((x[:, 4] > x[:, 2]).sum()),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("predictions", type=Path, help="Directory from ink_panels --output")
    a = parser.parse_args()
    for name in PANEL:
        row = record(a.cache / "panels", name, False)
        y = np.load(a.predictions / (name + ".npy"), allow_pickle=False)
        if y.shape != row["contrast"].shape or not np.isfinite(y).all():
            raise ValueError("Check saved score shape and values")
        for size in (32, 64):
            n, cells, ap0, h0, ap1, h1, w, wins = local_check(
                row["known"], row["label"], row["contrast"], y, size
            )
            print(
                json.dumps(
                    dict(
                        scroll=name,
                        size=size,
                        blocks=n,
                        cells=cells,
                        contrast_ap=ap0,
                        contrast_higher=h0,
                        axis_free_ap=ap1,
                        axis_free_higher=h1,
                        ap_wins=w,
                        higher_wins=wins,
                    )
                )
            )


if __name__ == "__main__":
    main()
