"""Recreate PHerc. 332 contact windows from the original sources on your machine.

Read the linked data terms before choosing --fetch. The resulting local cache
contains CT samples and reference lines and is not part of this software.
"""

import argparse
import hashlib
import json
import re
import shutil
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

DIGEST = "352480946c6114010f64649ed20f2127e5f2921bb266e9f210ff10b55cd9d205"
CT = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0332/volumes/20251211183505-2.399um-0.2m-78keV-masked.zarr/2/"
URL = "https://dl.ash2txt.org/datasets/spiral_datasets/PHerc0332/20251211183505/"
LINES = "slice_lines/PHerc0332_vcslices.volpkg.json/"


def raw(s, limit=20_000_000):
    for i in range(4):
        try:
            with urllib.request.urlopen(URL + s, timeout=35) as f:
                if not f.geturl().startswith(URL):
                    raise ValueError("Check source")
                data = f.read(limit + 1)
            if len(data) > limit:
                raise ValueError("Unexpected size")
            return data
        except OSError:
            if i >= 3:
                raise
            time.sleep(2**i)


def xyz(items):
    return np.array([a["position"] if isinstance(a, dict) else a for a in items], dtype="f8") / 4


def acquire(where):
    root = Path(where)
    root.mkdir(exist_ok=True, parents=True)
    listing = raw(LINES, 200000)
    names = sorted(set(re.findall(r'href="([a-zA-Z0-9_\-.]+\.json)"', listing.decode())))
    if len(names) != 51:
        raise ValueError("Check number of scoring lines")
    axis = raw("umbilicus/umbilicus.json", 200000)
    ctr = np.array([[a[k] for k in ("x", "y", "z")] for a in json.loads(axis)["control_points"]])
    if (root / "axis.npy").is_file():
        if not np.array_equal(ctr, np.load(root / "axis.npy")):
            raise ValueError("Check existing axis")
    else:
        np.save(root / "axis", ctr)

    def one(j):
        dest = root / f"geo{j:02d}.npz"
        if not dest.is_file():
            b = raw(LINES + names[j])
            rec = json.loads(b)
            p = xyz(rec["line_points"])
            c = xyz(rec["control_points"])
            assert 0 < len(c) <= len(p) and p.shape[1] == c.shape[1] == 3
            assert np.isfinite(p).all() and np.isfinite(c).all()
            tmp = dest.with_suffix(".wip.npz")
            np.savez(tmp, p=p, c=c, digest=hashlib.sha256(b).hexdigest())
            tmp.replace(dest)
        with np.load(dest) as f:
            return (
                len(f["p"]),
                len(f["c"]),
                np.ptp(f["p"][:, 2]),
                float(f["p"][:, 2].mean()),
                str(f["digest"]),
            )

    with ThreadPoolExecutor(max_workers=3) as pool:
        a = list(pool.map(one, range(len(names))))
    d = np.array([item[:4] for item in a])
    print(
        "counts",
        d[:, :2].sum(0),
        "ranges",
        np.round(np.quantile(d, [0, 0.25, 0.5, 0.75, 1], axis=0), 2),
    )
    digest = hashlib.sha256(axis + b"".join(bytes.fromhex(t[-1]) for t in a))
    if digest.hexdigest() != DIGEST:
        raise ValueError("Source list or axis changed")
    print("verified source digest", digest.hexdigest())


PLANE = np.array([-0.03257, 0.02003])
N = 6144
SPAN = 144


def readings(p, center):
    d = p[:, :2] - center
    u0 = np.unwrap(np.arctan2(d[:, 1], d[:, 0])) * (N / (2 * np.pi))
    direction = 1 if u0[-1] > u0[0] else -1
    u = direction * u0
    base = int(np.ceil(u.min()))
    num = int(np.floor(u.max())) - base + 1
    bins = np.arange(num) + base
    a = np.floor(np.minimum(u[1:], u[:-1])).astype(int) + 1
    b = np.floor(np.maximum(u[1:], u[:-1])).astype(int)
    steps = np.maximum(b - a + 1, 0)
    ids = np.repeat(np.arange(len(steps)), steps)
    h = a[ids] + np.arange(len(ids)) - np.repeat(steps.cumsum() - steps, steps)
    index = h - base
    subset = (index >= 0) & (index < num)
    h, index, ids = h[subset], index[subset], ids[subset]
    count = np.bincount(index, minlength=num)
    good = (count[index] == 1) & (u[ids + 1] > u[ids]) & (u[ids + 1] - u[ids] < 5)
    h, index, ids = h[good], index[good], ids[good]
    th = direction * h * (2 * np.pi / N)
    tangent = np.column_stack([-np.sin(th), np.cos(th)])
    aa = (d[ids] * tangent).sum(1)
    bb = (d[ids + 1] * tangent).sum(1)
    w = aa / (aa - bb)
    q = p[ids] * (1 - w[:, None]) + p[ids + 1] * w[:, None]
    data = np.full((num, 3), np.nan)
    data[index] = np.column_stack([np.linalg.norm(q[:, :2] - center, axis=1), q[:, 2], ids + w])
    return direction * bins, direction, data


def windows(p, axis):
    height = int(np.rint(p[0, 2] - (p[0, :2] - 2000) @ PLANE))
    center = np.array([np.interp(height, axis[:, 2], axis[:, j]) for j in [0, 1]])
    ang, sgn, d = readings(p, center)
    a = np.stack([d[:-N], d[N:]], axis=1)
    if np.nanmedian(a[:, 1, 0] - a[:, 0, 0]) < 0:
        a = a[:, ::-1]
    gap = a[:, 1, 0] - a[:, 0, 0]
    span = SPAN // 2
    wh = np.arange(span, len(a) - span)
    allfinite = np.r_[0, np.cumsum(~np.isfinite(gap))]
    count_bad = allfinite[wh + span + 1] - allfinite[wh - span]
    wh = wh[count_bad == 0]
    good = wh[
        (gap[wh - span] >= 10)
        & (gap[wh - span] <= 24)
        & (gap[wh + span] >= 10)
        & (gap[wh + span] <= 24)
    ]
    candidates = []
    levels = [len(wh), len(good)]
    if not len(good):
        return [], levels + [0] * 6
    m = ndi.minimum_filter1d(gap, 2 * span - 31, mode="nearest")
    good = good[(gap[good] == m[good]) & (gap[good] < 8) & (gap[good] >= 1.0)]
    levels.append(len(good))
    pidx = good[:, None] + np.arange(-span, span + 1)
    rr = a[pidx, :, 0]
    zz = a[pidx, :, 1]
    dd = rr[:, :, 1] - rr[:, :, 0]
    limits = (
        (dd >= 1.0).all(1)
        & (np.median(dd[:, :8], axis=1) >= 10)
        & (np.median(dd[:, -8:], axis=1) >= 10)
    )
    levels.append(int(limits.sum()))
    limits &= np.ptp(zz, axis=(1, 2)) <= 10.0
    levels.append(int(limits.sum()))
    limits &= np.max(np.abs(rr - rr[:, [0], :].mean(2, keepdims=True)), axis=(1, 2)) <= 52
    limits &= np.max(np.abs(rr - rr[:, [-1], :].mean(2, keepdims=True)), axis=(1, 2)) <= 52
    levels.append(int(limits.sum()))
    idx = np.where(limits)[0]
    mid = (rr[:, span, :]).mean(1)
    direct = ang[good] * (2 * np.pi / N)
    at = center[None, :] + mid[:, None] * np.column_stack((np.cos(direct), np.sin(direct)))
    used = []
    for i in idx[np.lexsort((good[idx], dd[idx, span]))]:
        if any(np.linalg.norm(at[i] - q) < 144 for q in used):
            continue
        used.append(at[i])
        candidates.append(
            dict(
                center=center,
                beg=ang[good[i] - span],
                step=sgn,
                ref=a[pidx[i]],
                closest=dd[i, span],
            )
        )
    levels.extend([len(used), sum(t["closest"] < 6 for t in candidates)])
    return candidates, levels


R = 64
HALF = 4
PLANES = np.arange(-HALF, HALF + 1)


def polar_grid(center, angle, step, d0, z0):
    theta = (angle + np.arange(SPAN + 1) * step) * (2 * np.pi / N)
    u = np.stack([np.cos(theta), np.sin(theta)], -1)
    rho = d0 + np.arange(-R, R + 1)
    xy = center + rho[None, :, None] * u[:, None, :]
    z = z0 + (xy - xy[0, R]) @ PLANE
    return np.dstack([xy, z])


def tasks(root, selected):
    ax = np.load(root / "axis.npy")
    for j in selected:
        with np.load(root / f"geo{j:02d}.npz") as f:
            p = f["p"]
        all_cases, _ = windows(p, ax)
        for k, case in enumerate(all_cases):
            for rev in [False, True]:
                raw = case["ref"][::-1] if rev else case["ref"]
                step = case["step"] * (-1 if rev else 1)
                angle = case["beg"] - SPAN * step if rev else case["beg"]
                d0, z0 = raw[0, :, :2].mean(0)
                xy = polar_grid(case["center"], angle, step, d0, z0)
                ref = raw[..., 0] - d0 + R
                z = np.stack(
                    [np.interp(ref[i], np.arange(len(r)), r[:, 2]) for i, r in enumerate(xy)]
                )
                assert abs(z - raw[..., 1]).max() < 0.01
                yield (j, k, int(rev)), xy, ref[0], ref


def bins(xy):
    lo = np.floor(xy.min(axis=(0, 1))).astype(int)
    hi = np.ceil(xy.max(axis=(0, 1))).astype(int)
    lo[2] -= HALF
    hi[2] += HALF
    return lo, hi


def patches(lo, hi):
    for tx in range(lo[0] // 128, hi[0] // 128 + 1):
        for ty in range(lo[1] // 128, hi[1] // 128 + 1):
            for tz in range(lo[2] // 128, hi[2] // 128 + 1):
                yield (tz, ty, tx), max(lo[2] - 128 * tz, 0), min(hi[2] - 128 * tz, 127)


def requests(items):
    grp = {}
    for key, xy, *_ in items:
        lo, hi = bins(xy)
        for b, a, e in patches(lo, hi):
            if b in grp:
                u, v = grp[b]
                a, e = min(a, u), max(e, v)
            grp[b] = (a, e)
    return grp


def chunk(cache, task):
    index, (a, b) = task
    start, stop = int(a) * 16384, (int(b) + 1) * 16384
    path = cache / ("_".join(map(str, (*index, a, b))) + ".bin")
    if path.exists():
        content = path.read_bytes()
        if len(content) != stop - start:
            raise ValueError(path.name)
        return index, (a, np.frombuffer(content, "u1").reshape(-1, 128, 128))
    url = CT + "/".join(map(str, index))
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{stop-1}"})
    for i in range(3):
        try:
            with urllib.request.urlopen(req, timeout=24) as f:
                if (
                    not f.geturl().startswith(CT)
                    or f.status != 206
                    or f.headers.get("Content-Range") != f"bytes {start}-{stop-1}/2097152"
                ):
                    raise ValueError(f"Bad partial CT response {f.status}")
                raw = f.read(stop - start + 1)
            if len(raw) != stop - start:
                raise ValueError("Check byte range")
            with path.open("xb") as fd:
                fd.write(raw)
            return index, (a, np.frombuffer(raw, "u1").reshape(-1, 128, 128))
        except OSError as exc:
            if getattr(exc, "code", 0) == 404:
                response = exc.read(500)
                if b"NoSuchKey" in response:
                    print("zero fill", index, flush=True)
                    raw = bytes(stop - start)
                    with path.open("xb") as fd:
                        fd.write(raw)
                    return index, (a, np.frombuffer(raw, "u1").reshape(-1, 128, 128))
                print("404", index, flush=True)
                raise
            if i >= 2 or getattr(exc, "code", 0) in [403, 503]:
                raise
            time.sleep(i + 1)


def reformat(lo, hi, blocks, grid):
    raw = np.empty(tuple((hi - lo + 1)[::-1]), dtype="u1")
    for b, a, e in patches(lo, hi):
        z, y, x = b
        offset, block = blocks[b]
        origin = np.asarray([128 * x, 128 * y, 128 * z + offset])
        l = np.maximum(origin, lo)
        h = np.minimum(origin + np.asarray(block.shape[::-1]), hi + 1)
        dst = tuple(slice(i, j) for i, j in zip((l - lo)[::-1], (h - lo)[::-1]))
        src = tuple(slice(i, j) for i, j in zip((l - origin)[::-1], (h - origin)[::-1]))
        raw[dst] = block[src]
    q = (grid - lo)[..., ::-1].transpose(2, 0, 1)
    strips = np.stack(
        [
            ndi.map_coordinates(
                raw,
                q + np.array([k, 0, 0])[:, None, None],
                order=1,
                output=np.float32,
                mode="nearest",
            )
            for k in PLANES
        ]
    )
    return strips


def group(root, idx, fetch=False):
    items = list(tasks(root, [idx]))
    dst = root / f"cuts{idx:02d}.npz"
    need = requests(items)
    volume = int(sum(16384 * (b - a + 1) for a, b in need.values()))
    if fetch and not dst.is_file() and items:
        pending = root / f"cuts{idx:02d}.wip.npz"
        from functools import partial

        where = root / "linecache" / str(idx)
        where.mkdir(exist_ok=True, parents=True)
        if shutil.disk_usage(root).free < volume + 179_000_000:
            raise OSError("Temporary space")
        blocks = {}
        jobs = sorted(need.items())
        with ThreadPoolExecutor(max_workers=2) as pool:
            for beg in range(0, len(jobs), 4):
                blocks.update(pool.map(partial(chunk, where), jobs[beg : beg + 4]))
        st = np.stack([reformat(*bins(grid), blocks, grid) for _, grid, _, _ in items])
        assert st.shape == (len(items), len(PLANES), SPAN + 1, 2 * R + 1)
        if shutil.disk_usage(root).free < st.nbytes + 150_000_000:
            raise OSError("Temporary storage")
        np.savez(
            pending,
            strips=st,
            index=np.array([k for k, *_ in items]),
            start=np.array([s for _, _, s, _ in items]),
            truth=np.array([t for *_, t in items]),
        )
        pending.replace(dst)
        # Release only this routine's own ephemeral byte ranges after packing them into the final strips.
        for index, (a, b) in jobs:
            (where / ("_".join(map(str, (*index, a, b))) + ".bin")).unlink()
    return [idx, len(items), len(need), volume, dst.is_file()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument(
        "--fetch", action="store_true", help="Fetch the source lines, axis and needed CT ranges"
    )
    parser.add_argument(
        "--section",
        type=int,
        choices=range(51),
        action="append",
        help="Only sample CT from the listed sections",
    )
    args = parser.parse_args()
    root = args.cache
    if args.fetch:
        acquire(root)
    ids = args.section or range(51)
    for j in ids:
        index, directions, count, size, present = group(root, j, args.fetch)
        print(
            json.dumps(
                dict(section=index, directions=directions, ranges=count, bytes=size, cached=present)
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
