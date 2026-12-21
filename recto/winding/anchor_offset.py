"""Check the label-to-mesh coordinate offset using CT intensities only."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import requests

from recto.flow.volume import BUCKET
from recto.stack.input import Scan
from recto.winding.anchor_reader import HOLD
from recto.winding.chart_reader import label_points
from recto.winding.data import source_file
from recto.winding.regional_scan import (
    JANUARY,
    TRANSFORM,
    TRANSFORM_SHA,
    Grid,
    coordinates,
    warp,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", type=Path, required=True)
    args = parser.parse_args()
    v = Scan(139, args.fetch, online=True)
    data = source_file(TRANSFORM, v.cache, True).read_bytes()
    if hashlib.sha256(data).hexdigest() != TRANSFORM_SHA:
        raise ValueError("Check registration")
    transform = json.loads(data)
    g = Grid(JANUARY, v.cache)
    for k in ["29", "30", "45", "43"]:
        q = v.grid(int(k))[0]
        s = next(x for x in HOLD["sites"] if x["winding"] == int(k))
        root = (
            v.plan["meshes"][k]["mesh"].split("/mesh/")[0]
            + "/surface-volumes/2.399um-0.22m-78keV-volume-20260102150214.zarr/2/"
        )
        y = s["row"] // 128
        x = s["col"] // 128
        r = requests.get(BUCKET + root + f"0/{y}/{x}", timeout=30)
        r.raise_for_status()
        surf = np.frombuffer(r.content, dtype="u1").reshape(109, 128, 128)
        rr, cc = np.indices((128, 128))
        rr = rr[::3, ::3].ravel()
        cc = cc[::3, ::3].ravel()
        ref = surf[54, rr, cc]
        shifts = [-12.0, -10.0, -9.0, -8.0, -7.5, -7.0, -6.0, -5.0, 0.0, 5.0]
        points = []
        for h in shifts:
            p = label_points(q, rr + 128 * y + 0.5 + h, cc + 128 * x + 0.5 + h)
            points.append((warp(p, transform) + 0.5) / 2 - 0.5)
        out = coordinates(g, np.vstack(points)).reshape(len(shifts), -1)
        print(
            json.dumps(
                [
                    "alignment",
                    int(k),
                    int(y),
                    int(x),
                    round(float(ref.std()), 3),
                    shifts,
                    [round(float(np.corrcoef(ref, row)[0, 1]), 5) for row in out],
                ]
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
