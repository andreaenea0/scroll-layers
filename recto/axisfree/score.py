"""Compare surfaces with a series of reference windings.

Every surface gets one winding offset, chosen once. Vertices are x, y, z, winding.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .tifxyz import dense, read


def nearest_winding(reference):
    """Distance from every vertex to the closest other winding: small where the reference is ambiguous."""
    out = np.full(len(reference), np.inf)
    w = reference[:, 3]
    trees = {k: cKDTree(reference[w == k, :3]) for k in np.unique(w)}
    for k in trees:
        for other in (k - 1, k + 1):
            if other in trees:
                d, _ = trees[other].query(reference[w == k, :3])
                out[w == k] = np.minimum(out[w == k], d)
    return out


def score(points, sheet, turn, reference, radius=4.0):
    """Shares of the reference within 2 and 4 voxels, share of matches on the wrong winding,
    and share of each winding covered by its largest single surface."""
    d, j = cKDTree(points).query(reference[:, :3], distance_upper_bound=radius)
    hit = np.isfinite(d)
    winding, s, t = reference[hit, 3].astype(int), sheet[j[hit]], turn[j[hit]]
    wrong = 0
    for k in np.unique(s):
        w, a = winding[s == k], t[s == k]
        best = max(
            np.unique(w - sign * np.floor(a + phase), return_counts=True)[1].max()
            for sign in (-1, 1)
            for phase in (0, 0.25, 0.5, 0.75)
        )
        wrong += len(w) - best
    largest = sum(np.unique(s[winding == w], return_counts=True)[1].max() for w in np.unique(winding))
    n = len(reference)
    return {
        "within2": float((d <= 2).sum() / n),
        "within4": float(hit.sum() / n),
        "wrong": float(wrong / max(hit.sum(), 1)),
        "largest": float(largest / n),
    }


def surfaces(folder):
    """Dense x, y, z points and surface index of every TIFXYZ in a folder."""
    points, sheet = [], []
    for k, path in enumerate(sorted(Path(folder).glob("*.tifxyz"))):
        step = 1 / json.loads((path / "meta.json").read_text(encoding="utf-8"))["scale"][0]
        x = dense(read(path), round(step / 2))
        points.append(x[:, ::-1])
        sheet.append(np.full(len(x), k))
    return np.concatenate(points), np.concatenate(sheet)


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("surfaces", help="folder with .tifxyz surfaces, each shorter than one turn")
    a.add_argument("reference", help=".npy with x, y, z, winding")
    a.add_argument("--clear", type=float, default=6.0, help="also score vertices this far from other windings")
    a = a.parse_args()
    points, sheet = surfaces(a.surfaces)
    reference = np.load(a.reference)
    gap = nearest_winding(reference)
    for name, keep in (("all", gap >= 0), ("clear", gap >= a.clear)):
        result = score(points, sheet, np.zeros(len(points)), reference[keep])
        print(name, int(keep.sum()), json.dumps({k: round(v, 3) for k, v in result.items()}))


if __name__ == "__main__":
    main()
