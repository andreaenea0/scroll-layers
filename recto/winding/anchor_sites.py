import argparse
from pathlib import Path

import numpy as np

from recto.stack.input import Scan
from recto.stack.layer_test import SITES
from recto.winding.anchor_reader import HOLD, offset, read_labels, reference
from recto.winding.chart_reader import label_points
from recto.winding.solver import inside


def reserve(ref, number, supervision, inklabels):
    sites = []
    shift = offset(number)
    h, w = np.array(ref.shape[:2]) * 20
    if tuple(supervision.shape) != (h, w) or tuple(inklabels.shape) != (h, w):
        raise ValueError("Check label convention")
    known = np.array([[y, x] for _, i, y, x, *_ in SITES if i == number])
    total = (
        np.pad((supervision > 0).astype(np.int32), ((1, 0), (1, 0)))
        .cumsum(0, dtype=np.int32)
        .cumsum(1, dtype=np.int32)
    )
    for y in range(192, h - 191, 32):
        for x in range(192, w - 191, 32):
            n = int(
                total[y - 160, x - 160]
                + total[y + 160, x + 160]
                - total[y - 160, x + 160]
                - total[y + 160, x - 160]
            )
            if n < 20000:
                continue
            if known.size and (np.max(abs(known - [y, x]), axis=1) < 448).any():
                continue
            mask = supervision[y - 160 : y + 160, x - 160 : x + 160] > 0
            n = int(mask.sum())
            if n < 20000:
                continue
            n1 = int((inklabels[y - 160 : y + 160, x - 160 : x + 160][mask] > 0).sum())
            if min(n1, n - n1) < 2000:
                continue

            def span(p):
                return slice(int((p - 159.5 - shift) // 20), int((p + 159.5 - shift) // 20) + 2)

            area = ref[span(y), span(x)]
            if not inside(area).all():
                continue
            point = label_points(ref, np.array([y - shift]), np.array([x - shift]))[0]
            sites.append((number, int(y), int(x), n, n1, int(point[2] // 192 * 192)))
    keep = []
    for rec in sorted(sites, key=lambda a: (-a[3], a[1], a[2])):
        if all(max(abs(y - rec[1]), abs(x - rec[2])) >= 384 for _, y, x, *_ in keep):
            keep.append(rec)
    return keep


def main():
    p = argparse.ArgumentParser(description="Recreate the distinct PHerc. 139 ink test windows")
    p.add_argument("--labels", type=Path, required=True)
    p.add_argument("--fetch", type=Path, required=True)
    p.add_argument("--mesh", type=Path)
    args = p.parse_args()
    v = Scan(139, args.fetch, online=True)
    result = []
    for group, numbers in [("native", [35, 39, 40, 41, 44]), ("aligned", [29, 30, 45, 43])]:
        for i in numbers:
            ref = reference(v, i, args.mesh)
            for j, y, x, n, ink, z in reserve(ref, i, *read_labels(args.labels, i)):
                result.append(
                    dict(
                        site=30 + len(result),
                        winding=j,
                        row=y,
                        col=x,
                        supervised=n,
                        ink=ink,
                        block=z,
                        labels=group,
                    )
                )
    if result != HOLD["sites"]:
        raise ValueError("Check window inventory")
    print("All", len(result), "sites and counts match.")


if __name__ == "__main__":
    main()
