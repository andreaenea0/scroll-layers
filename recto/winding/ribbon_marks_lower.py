# SPDX-License-Identifier: MIT
"""Reference extraction is isolated from reconstruction. Local files only."""
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
import json, sys, hashlib
import tifffile


def source(src):
    expected = [
        "42fabe35c92a5958dd4bc7d23ae58c9920f8af7cb1e045dbace5c3006a6a7a10",
        "12f7157965bbeee1dd7abb47ea4c51eab9a555482afe8e9d99da17dbc62d82fb",
        "354ee31dadb79971c05b443d8e2f35e0bb8bd22d5f05a246dd395d3bae5a820e",
    ]
    paths = [src / (k + ".tif") for k in "zyx"]
    assert [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths] == expected
    return np.stack([tifffile.imread(p) for p in paths], -1)


def setup(src, root):
    root.mkdir(exist_ok=True, parents=True)
    grid = source(src)
    p = grid[(grid > 0).all(-1)].astype("f8")
    centre = np.array([4352.0, 3328.0, 3584.0])
    axes = np.array([[-1.0, 0, 0], [0, 0, -1], [0.0, 1, 0]])
    axes = axes / np.linalg.norm(axes, axis=1, keepdims=True)
    lo = [-576, -1472]
    hi = [576, 1472]
    v = (p - centre) @ axes.T
    samples = np.stack([np.zeros(5), np.arange(-1152, 1153, 576)], 1)
    dist, k = cKDTree(v[:, :2]).query(samples)
    marks = np.rint(p[k]).astype(int)
    print("offsets", dist.round(2), "row", marks[:, 0])
    assert max(dist) < 8
    cfg = dict(center=centre.tolist(), axes=axes.tolist(), lo=lo, hi=hi, marks=marks.tolist())
    with (root / "mid5.json").open("x") as h:
        json.dump(cfg, h, indent=2)
    sub = np.flatnonzero(((v[:, :2] >= lo) & (v[:, :2] <= hi)).all(1))
    v = v[sub]
    print("evaluation", len(v), np.percentile(v[:, 2], (0, 5, 50, 95, 100)))
    with (root / "reference-lower.npz").open("xb") as h:
        np.savez_compressed(h, ref=v.astype("f4"))


if __name__ == "__main__":
    setup(Path(sys.argv[1]), Path(sys.argv[2]))
