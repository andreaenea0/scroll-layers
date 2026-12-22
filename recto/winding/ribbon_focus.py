# SPDX-License-Identifier: MIT
"""Trace around one native XYZ click. Orientation and displacement come from L2 CT."""
import argparse, json, time, hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np
from scipy import ndimage as ndi

from scroll_layers.scan import NativeScan, layout
from scroll_layers.volume import _HOST, _SCAN, _request, _write
from . import ribbon_click as click, ribbon_fault as fault, ribbon_graph as graph


class QuarterScan(NativeScan):
    """Decoded CT blocks with a cache distinct from level zero."""

    def __init__(self, url, cache, *, fetch=False, workers=4):
        m = _SCAN.fullmatch(str(url))
        if m is None or ".." in m[2]:
            raise ValueError("Use the public Vesuvius Zarr group URL")
        if type(workers) is not int or not 1 <= workers <= 16:
            raise ValueError("Choose 1 to 16 workers")
        self.base = f"https://{_HOST}/{m[1]}/volumes/{m[2]}/2"
        self.path = Path(cache) / "volumes" / m[1] / m[2] / "2"
        self.volume = m[2].split("-")[0]
        self.workers = workers
        self.fetch = fetch is True
        metadata = self.path / ".zarray"
        if not metadata.is_file():
            if not self.fetch:
                raise FileNotFoundError(f"Missing {metadata}. Use --fetch to stage public CT")
            data = _request(self.base + "/.zarray", 65536)
            layout(data)
            _write(metadata, data)
        if metadata.stat().st_size > 65536:
            raise ValueError("Oversized CT metadata")
        self.shape, self.compressed = layout(metadata.read_bytes())

    def stage(self, center):
        lo, hi = bounds(center, self.shape)
        keys = list(product(*(range(a // 128, (b - 1) // 128 + 1) for a, b in zip(lo, hi))))
        with ThreadPoolExecutor(self.workers) as pool:
            list(pool.map(self._ensure, keys))

        def load(k):
            return self._path(k).read_bytes()

        return assemble(lo, hi, load)


def bounds(center, shape):
    """Fixed native support. The quarter-resolution array has a half-cell offset."""
    q = np.asarray(center, dtype=float)
    if q.shape != (3,) or not np.isfinite(q).all() or np.max(abs(q - np.rint(q))) > 1.0e-6:
        raise ValueError("Expected one integer native ZYX coordinate")
    half = np.array([448, 544, 544])
    lo = np.floor((q - half - 1.5) / 4).astype(int)
    hi = np.ceil((q + half - 1.5) / 4).astype(int) + 1
    if (lo < 0).any() or (hi > np.asarray(shape)).any():
        raise ValueError("Select a point farther from the scan boundary")
    return lo, hi


def assemble(lo, hi, load):
    ct = np.empty(hi - lo, np.uint8)
    keys = list(product(*(range(a // 128, (b - 1) // 128 + 1) for a, b in zip(lo, hi))))
    for k in keys:
        b = load(k)
        if len(b) != 128**3:
            raise IOError("Invalid L2 block")
        origin = np.asarray(k) * 128
        a = np.maximum(lo, origin)
        z = np.minimum(hi, origin + 128)

        def sl(o):
            return tuple(slice(x, y) for x, y in zip(a - o, z - o))

        ct[sl(lo)] = np.frombuffer(b, dtype="u1").reshape((128,) * 3)[sl(origin)]
    return ct, 4 * lo + 1.5, len(keys)


def camera(ct, origin, mark):
    """Use a transverse normal so columns stay in native axial slices."""
    mark = np.asarray(mark, dtype=float)
    center = (mark - origin) / 4
    box = np.indices((33,) * 3, dtype="f4") - 16
    raw = ndi.map_coordinates(
        ct, box + center[:, None, None, None], order=1, output="f4", mode="constant", cval=np.nan
    )
    if not np.isfinite(raw).all() or np.ptp(raw) < 1:
        raise ValueError("No structure at this click")
    y, x = np.gradient(ndi.gaussian_filter(raw, 0.8), axis=(1, 2))
    arr = np.stack([y.ravel(), x.ravel()], 1).astype(float)
    r2 = (box**2).sum(0).ravel()
    weight = np.exp(-0.5 * r2 / 7**2)
    values, vectors = np.linalg.eigh(arr.T @ (arr * weight[:, None]))
    if values[-1] <= 1.0e-6:
        raise ValueError("No transverse normal")
    strength = float(1 - values[0] / values[1])
    normal = np.r_[0.0, vectors[:, -1]]
    # The solver locks onto a density drop. Estimate its sign at the actual
    # mark rather than assuming a cylindrical winding center.
    offset = box.reshape(3, -1).T
    depth = offset @ normal
    w = np.exp(-0.5 * ((r2 - depth**2) / 2.8**2 + depth**2 / 1.1**2))
    response = float(np.sum(w * (arr @ normal[1:])) / w.sum())
    if response > 0:
        normal = -normal
    down = np.array([-1.0, 0.0, 0.0])
    axes = np.stack([down, np.cross(down, normal), normal])
    cfg = dict(
        center=mark.tolist(),
        axes=axes.tolist(),
        lo=[-384, -512],
        hi=[384, 512],
        marks=[mark.astype(int).tolist()],
    )
    return cfg, dict(strength=strength, abs_edge=abs(response))


def fit(ct, origin, mark):
    cfg, info = camera(ct, origin, mark)
    f = graph.Frame(cfg, 4)
    t = time.monotonic()
    h = click.estimate(ct, origin, 4, cfg)
    before = h
    line, span = fault.fault(ct, origin, 4, f, h)
    if span.any():
        h = fault.estimate(ct, origin, 4, cfg, h)
    vertices = f.mesh(h)
    # Keep a guard band along the search direction and mark the fracture.
    delta = np.abs(f.axes[2]) * 104
    last = origin + 4 * (np.array(ct.shape) - 1)
    valid = np.all((vertices - delta >= origin) & (vertices + delta <= last), axis=-1)
    valid &= fault.mask(h.shape, line, span)
    if not np.isfinite(h).all() or valid.sum() < 16:
        raise ValueError("No usable surface")
    info.update(
        seconds=time.monotonic() - t,
        shape=list(h.shape),
        usable=int(valid.sum()),
        candidate_cut_columns=int(span.sum()),
        camera=cfg,
        digest=hashlib.sha256(h.tobytes()).hexdigest(),
        click_residual=float(abs(graph.interp(h, f.mc) - f.m[:, 2]).max()),
    )
    return dict(height=h, initial=before, valid=valid, info=info)


def save(dest, volume, result):
    from . import folio

    if dest.exists():
        raise FileExistsError(dest)
    info = result["info"]
    cfg = info["camera"]
    valid = result["valid"]
    f = graph.Frame(cfg, 4)
    xyz = f.mesh(result["height"])[..., ::-1].astype("<f4")
    if not np.isfinite(xyz).all() or (xyz[valid] < 0).any():
        raise ValueError("Invalid coordinates")
    xyz[~valid] = -1
    dest.mkdir(parents=True)
    target = dest / "sheet.tifxyz"
    folio.export(target, xyz, volume, info)
    path = target / "meta.json"
    meta = json.loads(path.read_text())
    meta["bbox"] = [op(xyz[valid], axis=0).tolist() for op in (np.min, np.max)]
    path.write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    np.savez_compressed(dest / "fit.npz", height=result["height"], initial=result["initial"], valid=valid)
    print(json.dumps(info, allow_nan=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("url", help="Public Vesuvius Zarr group at native ~9 µm")
    parser.add_argument("output", type=Path)
    parser.add_argument("--xyz", nargs=3, type=int, required=True, metavar=("X", "Y", "Z"))
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--fetch", action="store_true", help="Allow public CT downloads")
    a = parser.parse_args()
    if a.output.exists():
        parser.error("Use a new directory")
    mark = np.array(a.xyz[::-1])
    scan = QuarterScan(a.url, a.cache, fetch=a.fetch, workers=a.workers)
    ct, origin, count = scan.stage(mark)
    result = fit(ct, origin, mark)
    result["info"].update(
        blocks=count, source=scan.base, ct_sha256=hashlib.sha256(ct.tobytes()).hexdigest()
    )
    save(a.output, scan.volume, result)


if __name__ == "__main__":
    main()
