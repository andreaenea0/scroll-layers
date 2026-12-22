# SPDX-License-Identifier: MIT
"""Fixed PHerc. 211 comparison of local and global orientation from public surfaces."""
from pathlib import Path
import argparse, hashlib, io, json, time, urllib.request
from itertools import product
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
import tifffile

from . import ink_upright as up, folio_211 as f, folio_inputs as inputs
from .render_compat import Source

IDS = {
    "1": {
        "meta.json": "0928866a22b4e39c06e06d2f79848255ae902849",
        "x.tif": "d402865157080ac81b8251f89ff392ae9f516ddc",
        "y.tif": "d63d85f69ec2977401612d8cf9cf3076f085eefc",
        "z.tif": "bd7dba9357873c9b3b747fd33e7f155d713ec9fe",
    },
    "2": {
        "meta.json": "e79dea95d3c28b094668f80cf2bec997d7f7c524",
        "x.tif": "fd4640fce477bcd6bd404e621bacce747676dfde",
        "y.tif": "13246e496bc20162e544006ac9ee3734a4b6f49e",
        "z.tif": "1e4c339e79727f3ef6a1eb122d849761300cfe54",
    },
    "3": {
        "meta.json": "37bdc803d8e54f6d5c40601175958822096873bc",
        "x.tif": "4372651fee46c8db53ae734a8fd3c3d457d4f9af",
        "y.tif": "5511db57981911d0f15e4d9daacd1dbdb3b5a300",
        "z.tif": "428f3a49908bd9f9078782045b2cf2c32949c6ed",
    },
}
BASE = "https://raw.githubusercontent.com/kartoun/vesuvius-first-letters-pipeline/61afa563d1d221caf340a1612fe7a288cbf773d2/public_surfaces/PHerc0211/"
ANGLES = {1: -135, 2: 158, 3: 161}
TABLE = set(inputs.blocks())


def external(cache, index, fetch):
    folder = cache / ("s%d.tifxyz" % index)
    blobs = {}
    for file, h in IDS[str(index)].items():
        target = folder / file
        if not target.is_file() and fetch:
            with urllib.request.urlopen(BASE + folder.name + "/" + file, timeout=60) as resp:
                chunk = resp.read(1000000)
        else:
            chunk = target.read_bytes()
        if hashlib.sha1(b"blob " + str(len(chunk)).encode() + b"\x00" + chunk).hexdigest() != h:
            raise ValueError("Check GrowPatch Git blob")
        blobs[file] = chunk
        if not target.is_file():
            folder.mkdir(parents=True, exist_ok=True)
            with target.open("xb") as fp:
                fp.write(chunk)
    metadata = json.loads(blobs["meta.json"])
    if not np.allclose(metadata["scale"], 0.05):
        raise ValueError("Check scale")
    return np.stack([tifffile.imread(io.BytesIO(blobs[k + ".tif"])) for k in "xyz"], -1).astype("f")


class Strip(Source):
    """Use only the fixed public block list. The array outside it is masked."""

    def __init__(self, path):
        self.path = path
        self.workers = 1
        self.shape = np.array([19416, 7948, 7948])
        self.included = np.zeros((152, 63, 63), bool)
        for key in TABLE:
            self.included[key] = True

    def filename(self, key):
        return self.path / "/".join(map(str, key))

    def block(self, key):
        if tuple(key) not in TABLE:
            return np.zeros((128,) * 3, "u1")
        return np.memmap(self.filename(key), mode="r", dtype="u1", shape=(128,) * 3)

    def margin(self, zyx, radius=16):
        lo, hi = (np.floor((zyx + s * radius) / 128).astype(int) for s in (-1, 1))
        ok = ((lo >= 0) & (hi < self.included.shape)).all(-1)
        for side in product((False, True), repeat=3):
            idx = np.where(side, hi, lo)
            ok &= self.included[
                tuple(np.moveaxis(np.clip(idx, 0, np.array(self.included.shape) - 1), -1, 0))
            ]
        return ok

    def supported(self, p, n):
        return self.margin(np.nan_to_num(p, nan=-1.0), 10)


def project(points, reference):
    """Iterate in knot coordinates on the bilinear mesh. No ink used."""
    mask = (np.isfinite(reference) & (reference > 0)).all(-1)
    _, near = cKDTree(reference[mask]).query(points)
    uv = np.argwhere(mask)[near].astype(float)
    rr, cc = np.array(mask.shape) - 1
    for _ in range(9):
        i, j = np.clip(np.floor(uv), 0, [rr - 1, cc - 1]).astype(int).T
        a, b, c, d = reference[i, j], reference[i + 1, j], reference[i, j + 1], reference[i + 1, j + 1]
        ok = mask[i, j] & mask[i + 1, j] & mask[i, j + 1] & mask[i + 1, j + 1]
        u, v = (uv - np.stack((i, j), 1)).T[:, :, None]
        fitted = (1 - v) * ((1 - u) * a + u * b) + v * ((1 - u) * c + u * d)
        jac = np.stack(((1 - v) * (b - a) + v * (d - c), (1 - u) * (c - a) + u * (d - b)), 1)
        mat = jac @ jac.transpose(0, 2, 1)
        off = points - fitted
        if _ == 8:
            break
        diff = np.linalg.solve(mat + 1.0e-6 * np.eye(2), (jac @ off[..., None]))[..., 0]
        uv = np.clip(uv + np.clip(np.nan_to_num(diff), -1, 1), 0, [rr, cc])
    distance = np.linalg.norm(off, axis=1)
    return uv, np.where(ok, distance, np.inf)


def match(source, mesh, reference):
    live = up.geometry(mesh, 20)[0]
    z = mesh[..., 2]
    candidates = np.argwhere(live & (z >= 8608) & (z <= 9024) & source.margin(mesh[..., ::-1]))
    uv, err = project(mesh[tuple(candidates.T)].astype(float), reference.astype(float))
    good = err <= 3.0
    return candidates[good], uv[good], err[good]


def tasks(point):
    groups, ids = np.unique(point // 6, axis=0, return_inverse=True)
    for k, node in enumerate(groups):
        yield node * 6 + 2.5, np.flatnonzero(ids == k)


def run(source, mesh, index, sites, model, root, *, limit=None):
    """Only site coordinates determine which parts of the GrowPatch canvas to run."""
    root.mkdir(exist_ok=True, parents=True)
    geo = up.geometry(mesh, 20)
    count = 0
    for j, (center, ix) in enumerate(tasks(sites)):
        dest = root / f"{j:04d}.npz"
        if dest.exists():
            with np.load(dest, allow_pickle=False) as f0:
                if not np.array_equal(f0["ix"], ix) or not np.array_equal(f0["sites"], sites[ix]):
                    raise ValueError("Stale tile output")
            continue
        t = time.monotonic()
        q = 20 * (sites[ix] - center) + 71.5
        arrays = dict(ix=ix, sites=sites[ix])
        for method, score, valid, a in up.tile(
            source, mesh, 20, center, geo, model, ANGLES[index], index == 1
        ):
            values = up.project(ndi.gaussian_filter(score, 6), q)
            supported = up.project(valid.astype("f"), q) > 0.99999
            arrays[method] = np.where(supported, values, 0)
            arrays[method + "_ok"] = supported
            arrays[method + "_matrix"] = a
        arrays["seconds"] = time.monotonic() - t
        with dest.with_suffix(".part").open("wb") as f0:
            np.savez(f0, **arrays)
        dest.with_suffix(".part").replace(dest)
        print(index, j, len(ix), round(arrays["seconds"], 2), flush=True)
        count += 1
        if limit and count >= limit:
            return


def correlation(x, y):
    if np.std(x) == 0 or np.std(y) == 0:
        return 0.0
    return float(np.corrcoef(x, y)[0, 1])


def summarize(root, sites, uv, err, images, index):
    target = {
        k: f.interp(ndi.gaussian_filter(v.astype("f") / 255, 6), *(20 * uv - 0.5).T)
        for k, v in images.items()
    }
    y = {k: np.zeros(len(sites), "f") for k in up.RULES}
    hits = {k: 0 for k in up.RULES}
    total = 0.0
    angles = []
    for j, (center, ix) in enumerate(tasks(sites)):
        with np.load(root / f"{j:04d}.npz", allow_pickle=False) as tile:
            if not np.array_equal(ix, tile["ix"]) or not np.array_equal(sites[ix], tile["sites"]):
                raise ValueError("Missing or out-of-order sites")
            for k in up.RULES:
                y[k][ix] = tile[k]
                hits[k] += int(tile[k + "_ok"].sum())
            total += float(tile["seconds"])
            a = tile["local_matrix"]
            angles.append(float(np.degrees(np.arctan2(a[0, 1], a[0, 0]))))
    report = dict(
        surface="s%d" % index,
        sites=len(sites),
        global_angle=ANGLES[index],
        local_angles=angles,
        seconds=total,
        distance_median=float(np.median(err)),
        methods={},
    )
    for k, val in y.items():
        scores = {key: correlation(val, b) for key, b in target.items()}
        report["methods"][k] = dict(
            supported=hits[k], mean=float(np.mean(list(scores.values()))), maps=scores
        )
    return report


def main():
    from . import ink_setup
    import sys

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--surface", type=int, choices=[1, 2, 3])
    a = p.parse_args()
    src = a.cache / "villa-reader"
    if not a.fetch and not all((src / k).is_file() for k in ink_setup.FILES):
        p.error("Use --fetch once")
    ink_setup.install(src)
    sys.path.insert(0, str(src.resolve()))
    inputs.prepare(a.cache / "strip", a.fetch)
    scan = Strip(a.cache / "strip/local.zarr")
    seg = a.cache / "strip/segment"
    ref = np.stack(
        [f.checked(seg / inputs.GRID / (k + ".tif"), h) for k, h in zip("xyz", f.MESH_HASH)], -1
    )
    images = {
        k: f.checked(seg / "ink-detection" / (f.PREFIX + suffix + ".tif"), h)
        for k, (suffix, h) in f.SCORES.items()
    }
    model = up.read_one.load_reader("v3", a.cache, a.fetch)
    for index in [a.surface] if a.surface else [1, 2, 3]:
        mesh = external(a.cache, index, a.fetch)
        sites, uv, err = match(scan, mesh, ref)
        root = a.out / f"s{index}"
        run(scan, mesh, index, sites, model, root)
        report = summarize(root, sites, uv, err, images, index)
        (root / "metrics.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        print(index, report["sites"], {k: v["mean"] for k, v in report["methods"].items()}, flush=True)


if __name__ == "__main__":
    main()
