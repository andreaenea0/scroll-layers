# SPDX-License-Identifier: MIT
"""Fixed PHerc. 1203 sites and scoring intervals, using fewer of the ten marks."""
import argparse
import json
from pathlib import Path

import cv2
import numpy as np

from recto.winding import folio_transfer as old
from recto.winding import crossflow as method
from recto.winding import crossflow_1203 as trial

SUBSETS = ((0, 4), (0, 2, 4), (0, 1, 2, 4), (0, 2, 3, 4), (0, 1, 2, 3, 4))


def compare(raw, meshes):
    reports = []
    for subset in SUBSETS:
        rows = []
        for lo in old.Z0:
            # Eligibility uses all ten sites for the original, identical denominator.
            items = list(old.inputs(meshes, lo))
            use = np.asarray(subset)
            marks = [xyz[:, use, 1] for _, _, _, xyz in items]
            x = old.X[old.PINS[use]]
            z = np.array([lo, lo + old.EDGE])
            grids, info = method.reconstruct(raw, x, z, marks, old.BOX)
            for item, grid, stats in zip(items, grids, info["layers"], strict=True):
                name, ref, valid, _ = item
                keep = valid.copy()
                keep[:10] = keep[-10:] = False
                # Always score in the four original intervals, including for the corner fit.
                val = trial.summarize(trial.errors(ref, grid), keep)
                rows.append(dict(
                    id=name, start_z=lo, interior=val,
                    opposing_triangles=stats["before_mask"]["opposing_triangles"],
                    opposing_neighbors=stats["before_mask"]["opposing_neighbors"],
                ))
        reports.append(dict(subset=list(subset), rows=rows))
    return reports


def main():
    from recto.winding.ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("meshes", type=Path)
    a = p.parse_args()
    cv2.setNumThreads(1)
    raw = source(a.scan)
    meshes = {k: old.load(a.meshes / ("auto_grown_" + k)) for k in old.IDS}
    print(json.dumps(compare(raw, meshes), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
