"""Fetch the two PHerc. 1447 test windings and select the public Bridge windows."""

import hashlib
import json
import urllib.request as U
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import tifffile
from PIL import Image

srcA = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc1447/segments/"
srcB = "https://huggingface.co/datasets/YoussefMoNader/ink-8um-pherc1447-surfaces/resolve/7e4d918712a8d8642a6fdeee45b80217c1e98317/"
srcC = "https://raw.githubusercontent.com/ericnyt/vesuvius-3d-recto-stos/c322b77e830dde5fef8e264a37d8a7601706ea9f/configs/umbilicus/"
files = {}
for item, number in [(58, "20260928183143"), (60, "20260928183144")]:
    key = f"w{item:03d}"
    for name in ["meta.json", "x.tif", "y.tif", "z.tif"]:
        files[key + "/" + name] = (
            srcA + number + "-" + key + "/mesh/intermediate/tifxyz_flattened/" + name
        )
    for name in ["mask.png", "inklabels.png"]:
        files[key + "/" + name] = srcB + key + "/labels/" + name
files["umbilicus.json"] = srcC + "PHerc1447__20250521151220.json"


def fetch(root, key, online):
    output = root / key
    if not output.is_file() and online:
        with U.urlopen(files[key], timeout=45) as f:
            d = f.read(40_000_001)
        if not 50 < len(d) < 40_000_001:
            raise ValueError("Check file size")
        output.parent.mkdir(exist_ok=True, parents=True)
        with output.open("xb") as f:
            f.write(d)
    return output


DIGEST = {
    "w058/meta.json": "716dbcb2fd1290a009c402ef68a79dd1680f8843db20a1f425cff205be4dcb42",
    "w058/x.tif": "a1e898eb244421841fd9488d99eb184648935d4f2cf8cd77d55213141ef8afda",
    "w058/y.tif": "78ab2493045ff28009251a20c973024e07b8e46cc82992e1bf89f2dd4f25b225",
    "w058/z.tif": "ee0d5f4b834e7b67ad1cb471113a47dd8ce85c1ea2a251d3ec23ce5185033766",
    "w058/mask.png": "7f8d7e72acc4b3019a1a787e4dba00da6cf72dea3b01be255068780faf622ddd",
    "w058/inklabels.png": "ba15dd60fc24d249d2ba6f036f902d340df8c035221d648214e6bb426004b18b",
    "w060/meta.json": "5f7a640ac74811ad32404586ce751c9cf6ab19a3cb6e78c14d180c2dad3fac61",
    "w060/x.tif": "eb60515c235a9e4896cf9e18a1493ecc7b1f731f6c38335449383fa4103eb5b8",
    "w060/y.tif": "6040ae248e76cc51b48ad2d8168091235fcd5c68ce692670c0d833663b089f38",
    "w060/z.tif": "e726cb5cd606b96a44a731fcf334732e42aad19e0b5eb365ce9573cf1042e4c9",
    "w060/mask.png": "56752a81c88560cdac1321f004ddf95bd6c89f2713aab9eeb0f5dedd07d690bf",
    "w060/inklabels.png": "a8a4992895de72cb32d6dc33e42969ac77e34cc90354d7800eaaae25cb0778cb",
    "umbilicus.json": "54e9a785ce4ec6468e7f17c5a9286408e82b29983534c9ee8b11a7eebfa77fb6",
}


def pin(root, online):
    def item(key):
        p = fetch(root, key, online)
        return key, hashlib.sha256(p.read_bytes()).hexdigest()

    with ThreadPoolExecutor(4) as pool:
        got = dict(pool.map(item, files.keys()))
    if got != DIGEST:
        raise ValueError("Check PHerc. 1447 file digests")


def read(root, w):
    path = root / f"w{w:03d}"
    scale = json.loads((path / "meta.json").read_bytes())["scale"]
    grid = np.stack([tifffile.imread(path / (k + ".tif")) for k in "xyz"], -1)

    def png(key):
        with Image.open(path / (key + ".png")) as image:
            return np.asarray(image.convert("L"))

    mask, ink = png("mask"), png("inklabels")
    if ink.shape != mask.shape:
        raise ValueError("Mismatched canvases")
    return grid, np.array(scale)[::-1], mask, ink


def map_pixels(grid, scale, shape, r, c):
    """Match the centered vertex convention in the public Bridge test."""
    rc = np.column_stack([r, c])
    st = 0.5 * np.array(grid.shape[:2]) + (rc - 0.5 * (np.array(shape) - 1)) * scale
    anchors = np.floor(st).astype(int)
    ok = ((anchors >= 0) & (anchors < np.array(grid.shape[:2]) - 1)).all(1)
    v, u = (st - anchors).T
    i, j = np.clip(anchors, 0, np.array(grid.shape[:2]) - 2).T
    a, b, d, e = [grid[i + k, j + l].astype(float) for k, l in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    for q in (a, b, d, e):
        ok &= np.isfinite(q).all(1) & (q[:, 2] > 0) & ((q[:, :2] != -1).any(1))
    v = v[:, None]
    u = u[:, None]
    p = (1 - v) * ((1 - u) * a + u * b) + v * ((1 - u) * d + u * e)
    n = np.cross((1 - v) * (b - a) + v * (e - d), (1 - u) * (d - a) + u * (e - b))
    length = np.linalg.norm(n, axis=1)
    ok &= length > 1.0e-9
    return (
        p[:, ::-1].astype("f4"),
        (n[:, ::-1] / np.maximum(length, 1.0e-9)[:, None]).astype("f4"),
        ok,
    )


def select(root, w, selection="top", limit=20000):
    """Select 3 tiles by class balance, then apply deterministic stride and cap."""
    grid, scale, m, ink = read(root, w)
    h, width = ink.shape
    valid = m >= 100
    y = ink >= 128
    candidates = []
    for i in range(0, h, 512):
        for j in range(0, width, 512):
            mask = valid[i : i + 512, j : j + 512]
            if mask.sum() < 256:
                continue
            r, c = np.where(mask)
            r += i
            c += j
            p, n, ok = map_pixels(grid, scale, m.shape, r, c)
            valid[r[~ok], c[~ok]] = False
            count = int(ok.sum())
            pos = int(y[r[ok], c[ok]].sum())
            if count >= 256 and min(pos, count - pos) >= 32:
                candidates.append([min(pos, count - pos) + 0.05 * count, i, j, count, pos])
    candidates.sort(key=lambda t: -t[0])
    if selection == "top":
        chosen = candidates[:3]
    elif selection == "transfer":
        # Exclude the three primary tiles for optional follow-up testing.
        chosen = candidates[3:]
    else:
        raise ValueError(selection)
    windows = []
    for a, (_, i, j, total, pos) in enumerate(chosen, 1):
        r, c = np.where(valid[i : i + 512, j : j + 512])
        windows.append(np.column_stack([r + i, c + j, np.full_like(r, a)]))
    rows = np.concatenate(windows)
    if limit is not None and len(rows) > limit:
        rows = rows[:: max(1, len(rows) // limit)][:limit]
    r, c, t = rows.T
    p, n, ok = map_pixels(grid, scale, m.shape, r, c)
    if not ok.all():
        raise ValueError("Check geometry mask")
    line = np.array(json.loads((root / "umbilicus.json").read_bytes())["points_zyx"])
    radius = p[:, 1:] - np.stack([np.interp(p[:, 0], line[:, 0], k) for k in line.T[1:]], 1)
    n[(radius * n[:, 1:]).sum(1) < 0] *= -1
    return (p.astype(float), n.astype(float), y[r, c], t, r, c, line), candidates


def test_grid(cache, w, online):
    root = cache / "benchmark1447"
    pin(root, online)
    data, tiles = select(root, w)
    if w not in (58, 60) or len(data[2]) != 20000 or int(data[2].sum()) != {58: 8405, 60: 7306}[w]:
        raise ValueError("Check the labels and tile selection")
    return data, [a[1:3] for a in tiles[:3]]
