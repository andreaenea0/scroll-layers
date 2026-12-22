# SPDX-License-Identifier: MIT
"""Project axis-free CT predictions onto one published strip of PHerc. 172 w088.

Only the evaluator sees the mesh. The CT predictor is the standard InkCube.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import hashlib
from http.client import IncompleteRead
from itertools import product
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
from urllib.error import HTTPError
from urllib.request import urlopen

import cv2
import numpy as np
from numcodecs import blosc
from scipy import ndimage as ndi

from .ink_cube import InkCube
from .ink_tiles import tent

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
SEGMENT = "PHerc0172/segments/20250926153406-w088_20250926153406704_flatboi/"
SCANS = (
    "PHerc0172/volumes/20241024131838-7.910um-53keV-masked.zarr/0",
    "PHerc0172/volumes/20261206143101-7.910um-53keV-vctomo-pag80-masked.zarr/0",
)
SURFACES = (
    "surface-volumes/7.91um-53keV-volume-20241024131838.zarr/0/",
    "surface-volumes/7.91um-53keV-volume-20261206143101.zarr/0/",
)
FILES = {
    "0-x.tif": (
        "mesh/20250926153406-on-20241024131838-7.91um.tifxyz/x.tif",
        "2a2f998a21f4a8894819c332a87f9312adcbf0e18b1897b6cfb779c0a2996fa3",
    ),
    "0-y.tif": (
        "mesh/20250926153406-on-20241024131838-7.91um.tifxyz/y.tif",
        "cb3e4bb655e8d1a537fe05c212e33f53e31b2330b0daeaf9c6da637b4b7ee1b4",
    ),
    "0-z.tif": (
        "mesh/20250926153406-on-20241024131838-7.91um.tifxyz/z.tif",
        "fc140c3e561b01ddcec9d8b6a37768daf0fbd9fbc876b6a3a7db36e668fe77ab",
    ),
    "1-x.tif": (
        "mesh/20250926153406-on-20261206143101-7.91um.tifxyz/x.tif",
        "54337d11bb8e64126edc4e4b84c992545e86b64a896085a0cadd9af5b8cbaadf",
    ),
    "1-y.tif": (
        "mesh/20250926153406-on-20261206143101-7.91um.tifxyz/y.tif",
        "8ea57e9aca29d93ddbb217b3c6adb054ad6ff0ee6f9da938b03d968fd5b754f3",
    ),
    "1-z.tif": (
        "mesh/20250926153406-on-20261206143101-7.91um.tifxyz/z.tif",
        "0d2ca920adad7c44a083ee0ccb22d05e4bf0d3aa31fde9ca9317e11f79fb65a6",
    ),
    "0-times.tif": (
        "ink-detection/PHerc0172-20250926153406-7.91um-53keV-volume-20241024131838-20250713185324-timesformer_scroll5_july_retreat-tile64-stride16.tif",
        "ce314d618afbf0bb6603ab52f9385324044614673336b7f10b74330f4e8f1949",
    ),
    "1-times.tif": (
        "ink-detection/PHerc0172-20250926153406-7.91um-53keV-volume-20241024131838-20251222202946-timesformer_scroll5_november19-tile64-stride16.tif",
        "8706a95ef3f4a33e28ba93fd72afecd6e5a1130d3f4d563e5a46e97b1a2ec6f2",
    ),
    "2-times.tif": (
        "ink-detection/PHerc0172-20250926153406-7.91um-53keV-volume-20261206143101-20250713185324-timesformer_scroll5_july_retreat-tile64-stride16.tif",
        "1685e9fc98858c4f2f457f7278cae1524feeee976b95fc2c84ee8b95a90ab7a2",
    ),
    "3-times.tif": (
        "ink-detection/PHerc0172-20250926153406-7.91um-53keV-volume-20261206143101-20251222202946-timesformer_scroll5_november19-tile64-stride16.tif",
        "18db57b383dfd4d4e06b14a0e64b80b716dfaeed8842c91dcfd83c4117432cb1",
    ),
}
ROW, COL, HEIGHT, WIDTH = 10000, 1600, 800, 4800
STEPS = np.arange(-3, 4)
STRIDE = 192


def read_url(url, limit, missing=False):
    for attempt in range(4):
        try:
            with urlopen(url, timeout=38) as stream:
                data = stream.read(limit + 1)
            if len(data) > limit:
                raise ValueError("Check byte limit")
            return data
        except HTTPError as exc:
            body = exc.read(2048)
            if missing and exc.code == 404 and b"<Code>NoSuchKey</Code>" in body:
                key = url[len(BUCKET):]
                if ("<Key>" + key + "</Key>").encode() in body:
                    return None
            if (exc.code < 500 and exc.code != 429) or attempt == 3:
                raise
        except (OSError, IncompleteRead):
            if attempt == 3:
                raise
        time.sleep(2**attempt)


def image(root, filename, fetch):
    rel, digest = FILES[filename]
    path = root / filename
    if path.is_file():
        blob = path.read_bytes()
    elif fetch:
        blob = read_url(BUCKET + SEGMENT + rel, 42000000)
    else:
        raise FileNotFoundError(path)
    if hashlib.sha256(blob).hexdigest() != digest:
        raise ValueError(f"Check the released TIFF for {filename}")
    if not path.is_file():
        root.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as h:
            h.write(blob)
    result = cv2.imdecode(np.frombuffer(blob, "u1"), cv2.IMREAD_UNCHANGED)
    if result is None:
        raise ValueError(f"Could not decode {filename}")
    return result


def mesh(root, i, fetch):
    g = np.stack([image(root, f"{i}-{c}.tif", fetch) for c in "zyx"], axis=2)
    if g.shape != (728, 625, 3) or g.dtype != np.float32:
        raise ValueError("Unexpected mesh")
    return g.astype(float)


def reference(root, i, j, fetch):
    im = image(root, f"{2*i+j}-times.tif", fetch)
    if im.shape != (14560, 12500) or im.dtype != np.uint8:
        raise ValueError("Unexpected TimeSformer map")
    return im[ROW:ROW+HEIGHT, COL:COL+WIDTH].copy()


class Volume:
    """Read the compressed native level. Stream when no path is specified."""
    def __init__(self, scan, local=None):
        self.key = SCANS[scan] + "/"
        self.root = local

    @lru_cache(maxsize=96)
    def chunk(self, k):
        suffix = "/".join(map(str, k))
        if self.root is None:
            data = read_url(BUCKET + self.key + suffix, 128**3 + 4096, True)
            if data is None:
                return np.zeros((128,)*3, "u1")
        else:
            data = (self.root / suffix).read_bytes()
        if len(data) < 16 or int.from_bytes(data[4:8], "little") != 128**3:
            raise ValueError(f"Bad Blosc block at {k}")
        return np.frombuffer(blosc.decompress(data), dtype="u1").reshape((128,)*3)

    def box(self, lo, hi):
        lo, hi = np.asarray(lo), np.asarray(hi)
        out = np.empty(hi - lo, "u1")

        def copy_part(k):
            start = 128 * np.asarray(k)
            a, b = np.maximum(lo, start), np.minimum(hi, start + 128)
            at = tuple(map(slice, a - lo, b - lo))
            source = tuple(map(slice, a - start, b - start))
            out[at] = self.chunk(k)[source]

        axes = [range(a // 128, (b - 1) // 128 + 1) for a, b in zip(lo, hi)]
        with ThreadPoolExecutor(max_workers=5) as pool:
            list(pool.map(copy_part, product(*axes)))
        return out


def geometry(g, rows, columns, shift=0.5):
    """Native row/column coordinates at pixel centers, bilinear grid geometry."""
    y = (np.asarray(rows) + shift) / 20
    x = (np.asarray(columns) + shift) / 20
    i, j = np.floor(y).astype("i4"), np.floor(x).astype("i4")
    a, b = (y-i)[..., None], (x-j)[..., None]
    tl, tr, bl, br = g[i, j], g[i, j+1], g[i+1, j], g[i+1, j+1]
    ok = np.logical_and.reduce([(p > 0).all(-1) for p in (tl, tr, bl, br)])
    p = (1-a)*((1-b)*tl + b*tr) + a*((1-b)*bl + b*br)
    dy = (1-b)*(bl-tl) + b*(br-tr)
    dx = (1-a)*(tr-tl) + a*(br-bl)
    n = np.cross(dy, dx)
    norm = np.linalg.norm(n, axis=-1)
    ok &= norm > 1e-6
    n /= np.maximum(norm[..., None], 1e-6)
    return p, n, ok


def strip(g):
    pos, normals, accepted = [], [], []
    for r in range(ROW, ROW + HEIGHT, 32):
        rows = np.arange(r, min(r + 32, ROW + HEIGHT))[:, None]
        cols = np.arange(COL, COL + WIDTH)[None, :]
        p, n, ok = geometry(g, rows, cols)
        pos.append(p[ok].astype("f4"))
        normals.append(n[ok].astype("f4"))
        accepted.append(ok)
    valid = np.vstack(accepted)
    if valid.sum() != 3768000:
        raise ValueError("Check w088 support")
    return np.vstack(pos), np.vstack(normals), valid


def plan(p, n):
    """Bounding boxes for all seven offsets. Discard empty corners in queries()."""
    spread = 3.0 * np.abs(n.astype(float))
    lo = np.floor((p - spread - 256) / STRIDE).astype("i4") + 1
    hi = np.floor((p + spread) / STRIDE).astype("i4")

    def visit(axis, base, ix):
        if axis == 3:
            yield np.array(base, "i4"), ix
            return
        start, end = lo[ix, axis], hi[ix, axis]
        for k in range(start.min(), end.max() + 1):
            child = ix[(start <= k) & (k <= end)]
            if child.size:
                yield from visit(axis + 1, base + [STRIDE*k], child)

    yield from visit(0, [], np.arange(len(p), dtype="i4"))


def queries(p, n, origin, ix):
    xyz = p[ix, None].astype(float) + n[ix, None] * STEPS[:, None] - origin
    keep = ((xyz >= 0) & (xyz < 256)).all(-1)
    i, j = np.nonzero(keep)
    return (ix[i] * 7 + j).astype("i4"), xyz[i, j]


def digest(origin, index, loc):
    h = hashlib.sha256()
    for x in (origin, index, loc):
        h.update(np.ascontiguousarray(x))
    return h.hexdigest()


def predict(model, raw, loc, face=False):
    field = InkCube(raw, None, model, face=face)
    values = np.empty(len(loc), dtype="f4")
    for start in range(0, len(loc), 65536):
        values[start:start+65536] = field.at(loc[start:start+65536])
    return values, field.calls, field.model_seconds


def save(path, **what):
    with NamedTemporaryFile(dir=path.parent, delete=False) as h:
        np.savez(h, **what)
    Path(h.name).replace(path)


def tiles(p, n, folder):
    for base, ix in plan(p, n):
        path = folder / ("-".join(map(str, base)) + ".npz")
        yield path, base, ix


def infer(p, n, folder, args, iterator=tiles):
    from .ink_reader_v3 import reader, DIGEST

    vol = Volume(args.scan, args.volume)
    model = None
    count = 0
    folder.mkdir(parents=True, exist_ok=True)
    for path, base, ix in iterator(p, n, folder):
        if path.is_file():
            continue
        index, loc = queries(p, n, base, ix)
        if not len(index):
            continue
        if model is None:
            model = reader(args.weights, fetch=args.fetch, threads=args.threads)
        start = time.perf_counter()
        raw = vol.box(base, base + 256)
        begin = time.perf_counter()
        score, calls, model_s = predict(model, raw, loc, face=args.face)
        sec = time.perf_counter() - begin
        save(path, scan=args.scan, reader=DIGEST, origin=base, face=args.face,
             raw_sha256=hashlib.sha256(raw).hexdigest(),
             queries=digest(base, index, loc), score=score,
             calls=calls, model_s=model_s, cpu_wall_s=sec, io_s=begin-start)
        count += 1
        print(json.dumps(dict(tile=path.stem, probes=len(index), calls=calls,
                              cpu_wall_s=round(sec, 3), io_s=round(begin-start, 3))),
              flush=True)
        if count == args.limit:
            return


def assemble(p, n, folder, scan, face=False, iterator=tiles):
    from .ink_reader_v3 import DIGEST

    num = np.zeros(7 * len(p), dtype=float)
    den = np.zeros_like(num)
    stats = dict(crops=0, probes=0, calls=0, model_s=0., cpu_wall_s=0., io_s=0.)
    h = hashlib.sha256()
    for path, base, ix in iterator(p, n, folder):
        index, loc = queries(p, n, base, ix)
        if not len(index):
            continue
        with np.load(path, allow_pickle=False) as d:
            score = d["score"]
            if (int(d["scan"]) != scan or str(d["reader"]) != DIGEST
                or bool(d.get("face", False)) != face
                or not np.array_equal(d["origin"], base)
                or str(d["queries"]) != digest(base, index, loc)
                or score.shape != index.shape or not np.isfinite(score).all()):
                raise ValueError(f"Stale or corrupt tile {path}")
            h.update(base.tobytes())
            h.update(bytes.fromhex(str(d["raw_sha256"])))
            stats["crops"] += 1
            stats["probes"] += len(index)
            stats["calls"] += int(d["calls"])
            for key in ("model_s", "cpu_wall_s", "io_s"):
                stats[key] += float(d[key])
        w = tent(loc)
        num[index] += score * w
        den[index] += w
    if not (den > 0).all():
        raise ValueError("Incomplete strip")
    stats["tile_digest"] = h.hexdigest()
    num /= den
    return num.reshape(-1, 7).astype("f4"), stats


def corr(x, y):
    x = x.astype(float).ravel()
    y = y.astype(float).ravel()
    x -= x.mean()
    y -= y.mean()
    return float((x @ y) / np.sqrt((x @ x)*(y @ y)))


def alignment(g, vol, scan, fetch):
    """Check pixel phase on raw, high-passed CT with the released center layer."""
    if not fetch:
        raise ValueError("Use --fetch to compare against the S3 surface volume")
    def hp(a):
        return a - ndi.gaussian_filter(a, 3)

    for nx in (20, 42):
        r = 80 * 128 + np.arange(16, 112)[:, None]
        c = nx * 128 + np.arange(16, 112)[None, :]
        key = SEGMENT + SURFACES[scan] + f"0/80/{nx}"
        flat = np.frombuffer(read_url(BUCKET + key, 33*128**2), "u1")
        target = hp(flat.reshape(33, 128, 128)[16, 16:112, 16:112].astype("f4"))
        for shift in (0., .5):
            p, _, ok = geometry(g, r, c, shift)
            if not ok.all():
                raise ValueError("Incomplete alignment window")
            lo = np.floor(p.min((0, 1))).astype(int) - 1
            hi = np.ceil(p.max((0, 1))).astype(int) + 2
            y = ndi.map_coordinates(vol.box(lo, hi), (p-lo).transpose(2, 0, 1),
                                    order=1, output="f4")
            print(json.dumps(dict(scan=scan, column=int(c[0, 0]), shift=shift,
                                  ct_corr=corr(hp(y), target))))


def bandpass(x, valid):
    x = np.where(valid, x, 0).astype("f4")
    mask = valid.astype("f4")
    def smooth(sigma):
        def blur(t):
            return cv2.GaussianBlur(t, (0, 0), sigma, borderType=cv2.BORDER_REFLECT)
        return blur(x) / np.maximum(blur(mask), 1e-8)
    s = smooth(4)
    return (x, s, s - smooth(40))


def measures(x, y, valid):
    out = dict(n=int(valid.sum()), raw=corr(x[0][valid], y[0][valid]),
               smooth4=corr(x[1][valid], y[1][valid]),
               local4_40=corr(x[2][valid], y[2][valid]))
    for k, key in enumerate(("left", "middle", "right")):
        j = slice(k * (WIDTH//3), (k+1) * (WIDTH//3))
        m = valid[:, j]
        out[key] = dict(n=int(m.sum()), smooth4=corr(x[1][:, j][m], y[1][:, j][m]),
                        local4_40=corr(x[2][:, j][m], y[2][:, j][m]))
    return out


def evaluate(pred, valid, refs):
    results = {}
    for flag in (False, True):
        m = valid.copy()
        if flag:
            for ref in refs:
                m &= ref > 0
        maps = [bandpass(ref, m) for ref in refs]
        out = {"reference_pair": measures(*maps, m)}
        for name, a in pred.items():
            b = bandpass(a, m)
            out[name] = {k: measures(b, ref, m)
                         for k, ref in zip(("july", "november"), maps)}
        results["nonzero" if flag else "full"] = out
    return results


def project(y, valid):
    def expand(v):
        a = np.zeros_like(valid, dtype="f4")
        a[valid] = v
        return a
    return {"mean3": expand(y.mean(1)), "max2": expand(y[:, 1:6].max(1)),
            "center": expand(y[:, 3])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--scan", type=int, choices=[0, 1], required=True)
    parser.add_argument("--weights", type=Path, default=Path("reader-v3.pth"))
    parser.add_argument("--volume", type=Path, help="Local Zarr level 0 directory")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--limit", type=int, help="Maximum new 256-cubes in this run")
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--face", action="store_true", help="Use the experimental directional readout")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--align", action="store_true")
    mode.add_argument("--score", action="store_true")
    args = parser.parse_args()
    if args.threads < 1 or (args.limit is not None and args.limit < 1):
        parser.error("Use positive limits")
    cv2.setNumThreads(1)
    g = mesh(args.root, args.scan, args.fetch)
    tag = "face-v3" if args.face else "axis-free-v3"
    folder = args.root / f"{tag}-{args.scan}"
    if args.align:
        alignment(g, Volume(args.scan, args.volume), args.scan, args.fetch)
        return
    p, n, valid = strip(g)
    if args.plan:
        count = np.zeros(len(p)*7, dtype="u1")
        crops = 0
        for base, ix in plan(p, n):
            idx, _ = queries(p, n, base, ix)
            count[idx] += 1
            crops += int(bool(len(idx)))
        print(json.dumps(dict(scan=args.scan, sites=len(p), crops=crops,
                              probes=int(count.sum()), histogram=np.bincount(count).tolist())))
    elif args.score:
        y, stats = assemble(p, n, folder, args.scan, face=args.face)
        images = project(y, valid)
        refs = [reference(args.root, args.scan, j, args.fetch) for j in (0, 1)]
        results = evaluate(images, valid, refs)
        kind = "face-v3" if args.face else "v3"
        save(args.root / f"w088-{kind}-{args.scan}.npz", valid=valid, **images)
        print(json.dumps(dict(scan=args.scan, stats=stats, results=results, face=args.face),
                         allow_nan=False, sort_keys=True))
    else:
        if not (args.fetch or args.volume):
            parser.error("Use --fetch or supply --volume to read native CT")
        infer(p, n, folder, args)


if __name__ == "__main__":
    main()
