"""Audit original duplication and spatial overlap in the public acquisition frames."""

from pathlib import Path
import argparse
import json
import numpy as np
from PIL import Image

from .data import PLAN, source_file, source_mesh, read_xyz
from .solver import inside, area_map
from .evaluate import distances
from .restore import inputs, dataset


def original(i, volumes):
    base = PLAN["meshes"][str(i)]["mesh"].rsplit("/", 1)[0] + "/intermediate/tifxyz_original"
    paths = [source_file(f"{base}/{k}.tif", volumes.cache, volumes.online) for k in "xyz"]
    return np.stack([np.asarray(Image.open(p)) for p in paths], -1)


def alignment(a, b):
    b = b[4:-4, 4:-4]
    valid = inside(a)
    if a.shape != b.shape or not np.array_equal(valid, inside(b)):
        raise ValueError("Unexpected original grids")
    same = (a[valid] == b[valid]).all(axis=-1)
    delta = np.linalg.norm(a[valid][~same] - b[valid][~same], axis=-1)
    return dict(
        valid=int(valid.sum()),
        identical=int(same.sum()),
        changed=int((~same).sum()),
        changed_median=float(np.median(delta)),
    )


def overlap(q, refs):
    ok = inside(q)
    d = np.array([distances(q[ok], r) for r in refs])
    metrics = {}
    for i, dist in [*zip(("w045", "w046", "w047"), d), ("any", d.min(0))]:
        away = np.zeros_like(ok)
        away[ok] = dist > 4.0
        cells = away[1:, :-1] & away[:-1, :-1] & away[:-1, 1:] & away[1:, 1:]
        metrics[i] = dict(
            within2=int((dist <= 2).sum()),
            within4=int((dist <= 4).sum()),
            median=float(np.median(dist)),
            away_quads=int(cells.sum()),
            away_cm2=float(area_map(q)[cells].sum()),
        )
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proposals", type=Path)
    inputs(parser)
    args = parser.parse_args()
    v = dataset(args)
    out = {"original": alignment(original(45, v), original(46, v))}
    refs = [source_mesh(i, v)[0] for i in [45, 46, 47]]
    for key in ("review", "supported"):
        q = read_xyz(args.proposals / (key + ".tifxyz"))
        out[key] = overlap(q, refs)
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
