# SPDX-License-Identifier: MIT
"""Re-run the one-guide transfer task with a sparse or dense row on PHerc. 1203."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from . import carry, carry_transfer, folio, folio_transfer as old, geodesic


def bright_side(w, xy, row):
    """Choose one polarity by median CT difference across the supplied points."""
    p = xy - w.lo
    dx = np.gradient(p, axis=0)
    n = np.stack([dx[:, 1], -dx[:, 0]], -1)
    n /= np.maximum(1e-6, np.linalg.norm(n, axis=1, keepdims=True))
    offsets = np.array([-6, -4, -2, 2, 4, 6])
    xy = (p[:, None] + n[:, None] * offsets[None, :, None]).astype("f")
    samples = cv2.remap(w.read(w.zs[row]), xy, None, cv2.INTER_LINEAR).astype(float)
    return 1 if np.median(samples[:, 3:].mean(1) - samples[:, :3].mean(1)) >= 0 else -1


def trial(scan, items, lo):
    zs = np.arange(lo, lo + old.EDGE + 1, 4)
    if not items:
        return
    w = folio.Window(scan, items[0][1][0:1, ::16, :2], zs, old.BOX)
    velocity = carry.motion(w)
    for row in (0, len(zs) - 1):
        charts = geodesic.field(w, velocity, row)
        for tag, ref, valid, _ in items:
            if not valid[row, ::16].all():
                raise ValueError("Check guide sites")
            for stride in (96, 16):
                xy = ref[row, ::stride, :2]
                side = bright_side(w, xy, row)
                first, knots = geodesic.connect(charts, xy - w.lo, side)
                seeds = [("aligned", first, knots)]
                base, pins, _ = carry.seed(w, xy, row)
                seeds.append(("carry", base, pins))
                methods = []
                for name, curve, pins in seeds:
                    raw = carry.transport(curve, velocity, row, len(zs))
                    final, _ = carry.refine(w, raw, row, pins)
                    final = geodesic.fair(final, pins, row)
                    record = carry_transfer.compare(w, ref, valid, row, name, raw, final)
                    record["mark_error"] = float(abs(final[row, pins] + w.lo - xy).max())
                    methods.append(record)
                yield dict(
                    id=tag, start_z=lo, guide_z=int(zs[row]),
                    count=len(xy), polarity=side, methods=methods,
                )


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("meshes", type=Path, help="Local copy of PHerc1203/segments/raw")
    args = p.parse_args()
    cv2.setNumThreads(1)
    meshes = {i: old.load(args.meshes / ("auto_grown_" + i)) for i in old.IDS}
    data = source(args.scan)
    for lo in old.Z0:
        for report in trial(data, list(old.inputs(meshes, lo)), lo):
            print(json.dumps(report, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
