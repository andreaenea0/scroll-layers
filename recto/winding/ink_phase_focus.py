# SPDX-License-Identifier: MIT
"""Open a connected editable patch directly from a VC3D public volume URL."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
import tifffile

from scroll_layers.scan import NativeScan
from scroll_layers.volume import _HOST, _SCAN, _request, _write
from . import ink_focus, ink_phase


def remote_m7(url, shape, root, online, workers=4):
    """Use only the L0 M7 release for the actual CT acquisition."""
    import numcodecs

    value, uid, _, _ = ink_focus.source(url)
    name = _SCAN.fullmatch(value)[1]
    version = uid + "-surface-20260413222639-surface-m7-L0-th0.2.zarr"
    base = f"https://{_HOST}/{name}/representations/predictions/surfaces/{version}/0"
    dest = root / "surfaces" / name / version / "0"

    def data(k):
        path = dest / k.replace("/", ".")
        limit = 65536 if k == ".zarray" else 192**3 + 16
        if not path.is_file() and online:
            _write(path, _request(base + "/" + k, limit))
        if path.stat().st_size > limit:
            raise ValueError(f"Oversize M7 block {k}")
        return path.read_bytes()

    m = json.loads(data(".zarray"))
    codec = m.get("compressor") or {}
    if (
        m["shape"] != list(shape)
        or m["chunks"] != [192] * 3
        or m["dtype"] != "|u1"
        or m["order"] != "C"
        or m.get("dimension_separator") != "/"
        or m["zarr_format"] != 2
        or codec.get("id") != "blosc"
        or codec.get("cname") != "zstd"
        or m.get("filters")
    ):
        raise ValueError("Check M7 size, release and native grid")

    def box(lo, hi):
        if (lo < 0).any() or (hi > np.asarray(shape)).any():
            raise ValueError("M7 band outside the acquisition")
        a = lo // 192
        b = (hi - 1) // 192
        grid = np.empty(tuple(hi - lo), "u1")

        def fill(offset):
            k = a + offset
            compressed = data("/".join(map(str, k)))
            if len(compressed) < 16 or int.from_bytes(compressed[4:8], "little") != 192**3:
                raise ValueError("Check M7 decoded block length")
            block = np.frombuffer(numcodecs.Blosc().decode(compressed), "u1").reshape((192,) * 3)
            left = np.maximum(lo, k * 192)
            right = np.minimum(hi, (k + 1) * 192)

            def window(origin):
                return tuple(slice(x, y) for x, y in zip(left - origin, right - origin))

            grid[window(lo)] = block[window(k * 192)]
            return hashlib.sha256(block).digest(), int(block.max() == 0), len(compressed)

        with ThreadPoolExecutor(workers) as pool:
            facts = list(pool.map(fill, np.ndindex(*(b - a + 1))))
        box.info = dict(
            url=base,
            blocks=len(facts),
            zero_blocks=sum(x[1] for x in facts),
            digest=hashlib.sha256(b"".join(x[0] for x in facts)).hexdigest(),
            compressed_bytes=sum(x[2] for x in facts),
        )
        return grid

    return box


def cube(scan, start):
    """Read exactly one native 256 cube from already staged 128 cubes."""
    out = np.empty((256,) * 3, "u1")
    for k in ink_focus.keys(start, np.full(3, 256)):
        base = np.asarray(k) * 128
        lo = np.maximum(base, start)
        hi = np.minimum(base + 128, start + 256)

        def window(origin):
            return tuple(slice(x, y) for x, y in zip(lo - origin, hi - origin))

        block = np.fromfile(scan._path(k), "u1").reshape((128,) * 3)
        out[window(start)] = block[window(base)]
    return out


def reader(cache, online, threads):
    from . import ink_setup, ink_reread

    tree = cache / "villa-reader"
    if not online and not all((tree / k).is_file() for k in ink_setup.FILES):
        raise ValueError("Reader source missing. Use --fetch to populate this cache.")
    ink_setup.install(tree)
    sys.path.insert(0, str(tree.resolve()))
    return ink_reread.v4(cache / "reader-v4.pth", online, threads)


def run(a):
    t = time.monotonic()
    url, uid, pitch, declared = ink_focus.source(a.url)
    xyz, level = ink_focus.focus(a.xyz, a.level, declared)
    out, cache = a.out.resolve(), a.cache.resolve()
    ct = a.ct_cache.resolve() if a.ct_cache else cache
    if (
        out.exists()
        or out.is_relative_to(ct / "volumes")
        or out.is_relative_to(cache / "surfaces")
        or ct.is_relative_to(out)
        or cache.is_relative_to(out)
        or a.threads < 1
    ):
        raise ValueError("Use positive threads and a new folder outside the scan tree")
    if a.ct_only and a.stability:
        raise ValueError("The stability test needs M7")
    scan = NativeScan(url, ct, fetch=a.fetch, workers=a.workers)
    origins = ink_phase.centered(scan.shape, xyz[::-1], a.tiles)
    low = origins.min(0)
    size = origins.max(0) - low + 256
    needed = ink_focus.keys(low, size)
    missing = sum(not scan._path(k).is_file() for k in needed)
    spec = dict(
        mode="mark",
        source=url,
        volume=uid,
        shape_zyx=list(scan.shape),
        voxel_um=pitch,
        working_level=level,
        focus_xyz=xyz.tolist(),
        origin_zyx=low.tolist(),
        size_zyx=size.tolist(),
        blocks=len(needed),
        new_decoded_mib=2 * missing,
        project=a.project,
        sheet="patch.tifxyz",
        uses_m7=not a.ct_only,
        stability=a.stability,
        v4=a.v4,
    )
    if a.plan:
        print(json.dumps(spec))
        return spec
    m7 = None if a.ct_only else remote_m7(url, scan.shape, cache, a.fetch, a.workers)
    with ThreadPoolExecutor(scan.workers) as pool:
        list(pool.map(scan._ensure, needed))

    def get(o):
        return cube(scan, o)

    obj, sheet, info = ink_phase.reconstruct(origins, xyz, get, m7, stability=a.stability)
    block, ok = obj.cut(sheet, get)
    spec["reconstruction"] = info
    if m7:
        spec["m7"] = m7.info
    if a.v4:
        prob = ink_phase.span.read(block, ok, reader(cache, a.fetch, a.threads))
    out.mkdir(parents=True, exist_ok=False)
    ink_phase.span.export(out / "patch.tifxyz", sheet, obj.base, uid)
    tifffile.imwrite(out / "valid.tif", ok.astype("u1") * 255, metadata=None)
    tifffile.imwrite(out / "surface.tif", block[..., 9].copy(), metadata=None)
    tifffile.imwrite(out / "stack.tif", np.moveaxis(block, 2, 0), photometric="minisblack", metadata=None)
    if a.v4:
        tifffile.imwrite(out / "ink.tif", prob, metadata=None)
    if a.project:
        spec["blocks_sha256"] = ink_focus.materialize(scan, needed, out / "ct.zarr", uid, pitch)
    spec["seconds"] = round(time.monotonic() - t, 2)
    ink_focus.save(out / ("focus.json" if a.project else "patch.json"), spec)
    print(json.dumps({k: v for k, v in spec.items() if k != "blocks_sha256"}, allow_nan=False))
    return spec


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("url")
    p.add_argument("out", type=Path)
    p.add_argument("--xyz", required=True, help="VC3D Focus X,Y,Z at working level")
    p.add_argument("--level", type=int)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--ct-cache", type=Path)
    p.add_argument(
        "--fetch", action="store_true", help="Fetch missing public chunks and requested weights"
    )
    p.add_argument("--project", action="store_true", help="Also write a sparse VC3D-compatible CT")
    p.add_argument("--ct-only", action="store_true", help="Use local tilt instead of M7 phase")
    p.add_argument("--stability", action="store_true")
    p.add_argument("--v4", action="store_true", help="Read the patch using Reader V4")
    p.add_argument("--plan", action="store_true", help="Report raw CT footprint after opening metadata")
    p.add_argument("--tiles", nargs=3, type=int, default=[2, 2, 2], metavar=("NZ", "NY", "NX"))
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--workers", type=int, default=4)
    run(p.parse_args())


if __name__ == "__main__":
    main()
