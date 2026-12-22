# SPDX-License-Identifier: MIT
"""Read the six public ink maps for the known-surface 841 control.

Image identifiers and expected statistics from phantom755/papyrus-ink-3d,
d84a604ee971cad4da5df2323e220b5a47653a39. Data CC BY-NC 4.0.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
import tifffile

from . import ink_841 as source, ink_841_all as bench


FILES = [
    [
        "20260220213127-w00/ink-detection/PHerc0841-20260220213127-9.366um-1.2m-113keV-volume-20250821151531-20261019111505-reader-v3-tile384-stride192.tif",
        6451252,
        "6af789dd3001143a55875e0b6ccf7973e8a32cbc97bd35f6fb625038c5e33916",
    ],
    [
        "20260220213127-w00/ink-detection/PHerc0841-20260220213127-9.366um-1.2m-113keV-volume-20250821151531-20261128161652-reader-v4-tile384-stride192.tif",
        6682377,
        "cf5bae72516b1869b2a43a3b8933f0d7b50a8d59d6fe9b1ae2a2737dc53bba40",
    ],
    [
        "20260220214732-auto_grown_20260220144552896/ink-detection/PHerc0841-20260220214732-9.366um-1.2m-113keV-volume-20250821151531-20261019111505-reader-v3-tile384-stride192.tif",
        6639069,
        "4a5dedb6320af5e21d22f717884e6cb4795fd8e0cad7adc19e579d59c7735401",
    ],
    [
        "20260220214732-auto_grown_20260220144552896/ink-detection/PHerc0841-20260220214732-9.366um-1.2m-113keV-volume-20250821151531-20261128161652-reader-v4-tile384-stride192.tif",
        6925106,
        "52fc5b539fec9aecebd72e9652ca1cdc6a7f4ecb1930ecf2bdf796e15b2626b6",
    ],
    [
        "20260221022814-auto_grown_20260220174252405/ink-detection/PHerc0841-20260221022814-9.366um-1.2m-113keV-volume-20250821151531-20261019111505-reader-v3-tile384-stride192.tif",
        6005255,
        "f4c85dcf06394589373ce6d6652e5133bd85059743381fee7f3b098095c0eca6",
    ],
    [
        "20260221022814-auto_grown_20260220174252405/ink-detection/PHerc0841-20260221022814-9.366um-1.2m-113keV-volume-20250821151531-20261128161652-reader-v4-tile384-stride192.tif",
        6312776,
        "666dc2e161e6f9f19340049dc9d025b900f4c19ed4b5accfcb7693067e9f4cde",
    ],
]
ORIGINAL = np.array(
    [
        [[0.907702882252504, 0.8052503713226498], [0.8955494327655937, 0.7715943226419313]],
        [[0.888973872025066, 0.8321100241385839], [0.878040831358354, 0.8134431021267514]],
        [[0.8060038221053293, 0.6794915411052775], [0.7365631175534748, 0.607134847908483]],
    ]
)
NAMES = ("v3", "v4")


def check(folder, cache, online):
    root = cache / "benchmark841"
    with np.load(folder / "labels.npz", allow_pickle=False) as f:
        rows = np.column_stack([f["r"], f["c"]])
        surface = f["surface"]
    if len(rows) != 146787:
        raise ValueError("Check sample size")
    fields = {name: np.full(len(rows), np.nan) for name in (*NAMES, "v3_shift", "v4_shift")}
    for i, k in enumerate(source.targets):
        inside = surface == i
        n, m = [np.asarray(source.grid(root, k, t, online)[0].shape[:2]) for t in source.tags]
        uv = ((rows[inside] + 0.5) * (m / n) - 0.5) * 20 - 0.5
        for j, name in enumerate(NAMES):
            key, size, digest = FILES[i * 2 + j]
            if not key.startswith(k + "/ink-detection/") or ("reader-" + name + "-") not in key:
                raise ValueError("Check map")
            path = source.obtain(root, key, online)
            if path.stat().st_size != size or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
                raise ValueError("Check TIFF")
            img = tifffile.imread(path)
            if np.any(img.shape != 20 * m):
                raise ValueError("Check canvas dimensions")
            for offset, suffix in [(0, ""), (0.5, "_shift")]:
                fields[name + suffix][inside] = ndi.map_coordinates(
                    img, (uv + offset).T, order=1, output=np.float64, mode="constant", cval=np.nan
                )
    if not all(np.isfinite(v).all() for v in fields.values()):
        raise ValueError("Missing coverage")
    tests = bench.metrics(folder, fields)
    matched = np.array(
        [[[row[k][g] for g in ("auc", "ap")] for k in NAMES] for row in tests["old"]["rows"]]
    )
    err = float(np.abs(ORIGINAL - matched).max())
    return dict(reproduction_max_difference=err, pass_reproduction=err < 0.0001, tests=tests)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    print(json.dumps(check(args.folder, args.cache, args.fetch), allow_nan=False))


if __name__ == "__main__":
    main()
