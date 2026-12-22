"""Public windings of PHerc. 139 inside a box, for score.py: python -m recto.axisfree.reference OUT.npy --box Z0 Y0 X0 Z1 Y1 X1

OUT.npy holds x, y, z in native voxels and the winding number. Consecutive windings that lie on each other are listed:
no tool can be right on both, and the sheet beside them has lost its number."""

import argparse
import io
import itertools
import json
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tifffile
from scipy.spatial import cKDTree

LIST = Path(__file__).parents[1] / "winding" / "inputs.json"


def windings():
    """x, y, z, winding of every vertex of the public meshes pinned in recto/winding/inputs.json."""
    source = json.loads(LIST.read_text(encoding="utf-8"))

    def load(item):
        number, mesh = item
        parts = []
        for name in "xyz":
            with urllib.request.urlopen(f"{source['bucket']}{mesh['mesh']}/{name}.tif", timeout=60) as f:
                parts.append(tifffile.imread(io.BytesIO(f.read())))
        grid = np.stack(parts, -1).astype(np.float32)
        point = grid[(grid > 0).all(-1)]
        return np.c_[point, np.full(len(point), int(number), np.float32)]

    with ThreadPoolExecutor(8) as pool:
        return np.concatenate(list(pool.map(load, source["meshes"].items())))


def coinciding(reference, near=4.0, share=0.1):
    """Consecutive windings with more than `share` of the vertices of the first within `near` voxels of the second."""
    number = reference[:, 3].astype(int)
    found = []
    names = np.unique(number)
    for a, b in itertools.pairwise(names):
        tree = cKDTree(reference[number == b][:, :3])
        distance, _ = tree.query(reference[number == a][:, :3], distance_upper_bound=near)
        part = float(np.isfinite(distance).mean())
        if part > share:
            found.append((int(a), int(b), part))
    return found


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree.reference", description=__doc__)
    a.add_argument("out", type=Path)
    a.add_argument("--box", type=int, nargs=6, metavar=("Z0", "Y0", "X0", "Z1", "Y1", "X1"))
    a = a.parse_args()
    points = windings()
    if a.box:
        low, high = np.array(a.box[2::-1]), np.array(a.box[:2:-1])
        points = points[((points[:, :3] >= low) & (points[:, :3] < high)).all(1)]
    np.save(a.out, points)
    print(f"{len(points)} vertices, windings {sorted(set(points[:, 3].astype(int).tolist()))}")
    for first, second, part in coinciding(points):
        print(f"windings {first} and {second} coincide on {part:.0%} of winding {first}")


if __name__ == "__main__":
    main()
