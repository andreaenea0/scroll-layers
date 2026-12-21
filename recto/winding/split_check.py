"""Compare two native grids on public raw acquisitions and count separated ridges.

The proposed TIFXYZ is an existing published prediction. The winding identified
as 46 is used only to define and score this new local comparison.
"""

import argparse
import hashlib
import io
import json
import time
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
import tifffile
from recto.stack.input import Scan
from recto.winding.solver import inside, frame, intersect
from recto.flow.volume import BUCKET, KEYS
from recto.winding.fine import fine_zyx, FINE, ridges
from recto.stack.material import hits
import sys

URL = "https://raw.githubusercontent.com/andreaenea0/scroll-layers/57d340d8aa205a00ff5055233a5358033201f1a2/recto/winding/ph139-45-47-review.zip"
CHECK = "d4fafa3730eab973e2000f5fc8457e210d4ac6eee776d8a1472095e483d8a4e4"


def proposal(cache, online):
    dest = Path(cache) / "published-review.zip"
    if not dest.is_file():
        if not online:
            raise FileNotFoundError(dest)
        with urllib.request.urlopen(URL, timeout=50) as r:
            raw = r.read(3_000_000)
        if hashlib.sha256(raw).hexdigest() != CHECK:
            raise ValueError("Check published proposal")
        with dest.open("xb") as h:
            h.write(raw)
    body = dest.read_bytes()
    if hashlib.sha256(body).hexdigest() != CHECK:
        raise ValueError("Unexpected local archive")
    with zipfile.ZipFile(io.BytesIO(body)) as z:

        def array(axis):
            [nm] = [a for a in z.namelist() if a.endswith("/" + axis + ".tif")]
            return tifffile.imread(io.BytesIO(z.read(nm)))

        return np.stack([array(a) for a in "xyz"], -1).astype(float)


def positions(cache, online=False):
    scan = Scan(139, cache, online)
    review = proposal(cache, online)
    mid = scan.grid(46)[0]
    valid = inside(mid)
    p = mid[valid]
    d = frame(mid)[valid]

    def crossing(surface):
        a, b, *_ = intersect(p, d, surface)
        return np.where(b, a, np.nan)

    lo = crossing(scan.grid(45)[0])
    hi = crossing(scan.grid(47)[0])
    prop = crossing(review)
    selected = (p[:, 2] >= 4197) & (p[:, 2] <= 6335) & (np.abs(lo) > 4)
    core = selected & (lo < -4) & (hi > 4)
    return dict(
        p=p, d=d, index=np.argwhere(valid), lo=lo, hi=hi, prop=prop, selected=selected, core=core
    )


GRID = {"native": (KEYS["raw"] + "/0", (20974, 6621, 6621)), "fine": (FINE, (4825, 8993, 8080))}
X = np.arange(-6.0, 86.0, 0.5)


def sampling(data, acquisition):
    key, shape = GRID[acquisition]
    p, d = data["p"], data["d"]
    lo, hi, proposed = data["lo"], data["hi"], data["prop"]
    span = hi - lo
    valid = data["core"] & (span <= 80) & (proposed - lo > 4) & (hi - proposed > 4)
    q = p + d * lo[:, None]
    if acquisition == "fine":
        direction = fine_zyx(q + d) - fine_zyx(q)
        origin = fine_zyx(q)
    else:
        origin = q[:, ::-1]
        direction = d[:, ::-1]
    for t in [-6, (span + 6)[:, None]]:
        y = origin + direction * t
        valid &= np.all((y >= 0) & (y < np.array(shape) - 1), axis=1)
    ids = np.flatnonzero(valid)
    i, j = np.where(X[None, :] <= (span[ids] + 6)[:, None])
    pts = origin[ids[i]] + X[j, None] * direction[ids[i]]
    return ids, i, j, np.ascontiguousarray(pts)


def split(points):
    """Include every source block that can contribute to trilinear interpolation."""
    corner = np.floor(points).astype(np.int32)
    n = 128
    origin = corner // n
    edge = corner % n == n - 1
    scale = np.array([10000, 100, 1], np.int32)
    if np.any(origin >= 99):
        raise ValueError("Check chunk grid")

    def groups():
        for shifts in np.ndindex(2, 2, 2):
            use = np.ones(len(points), bool)
            for k, t in enumerate(shifts):
                if t:
                    use &= edge[:, k]
            ids = np.flatnonzero(use)
            code = (origin[ids] + np.asarray(shifts, np.int32)) @ scale
            yield code, ids

    codes, idx = map(np.concatenate, zip(*groups()))
    order = codes.argsort(kind="stable")
    unique, starts = np.unique(codes[order], return_index=True)
    for code, lo, hi in zip(unique, starts, np.r_[starts[1:], len(order)], strict=True):
        key = tuple(map(int, [code // 10000, code // 100 % 100, code % 100]))
        seq = idx[order[lo:hi]]
        u = corner[seq, 0] - 128 * key[0]
        a = max(int(u.min()), 0)
        b = min(int(u.max()) + 1, 127)
        yield key, a, b, seq


def sparse_chunk(url):
    """Ask S3 for the full key if a range error has no XML body."""
    error = None
    for wait in [0, 7, 18] + [30] * 3:
        if wait:
            time.sleep(wait)
        try:
            with urllib.request.urlopen(url, timeout=45) as f:
                if f.status != 200:
                    raise ValueError("Check fallback key")
                body = f.read(2097153)
                if len(body) != 2097152:
                    raise ValueError("Unexpected raw tile size")
                return np.frombuffer(body, dtype="u1").reshape((128,) * 3)
        except OSError as exc:
            error = exc
            if getattr(exc, "code", None) == 404:
                response = exc.read(2048)
                if b"<Code>NoSuchKey</Code>" in response:
                    return None
                if not response:
                    continue
                raise
            if getattr(exc, "code", None) in (401, 403):
                raise
    raise error


def read_range(url, a, b):
    start = a * 16384
    length = (b + 1 - a) * 16384
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start+length-1}"})
    for trial in range(6):
        try:
            with urllib.request.urlopen(req, timeout=45) as f:
                if (
                    f.status != 206
                    or f.headers.get("Content-Range") != f"bytes {start}-{start+length-1}/2097152"
                ):
                    raise ValueError(f"Bad CT byte range response {f.status}")
                body = f.read(length + 1)
            if len(body) != length:
                raise ValueError("Check byte range")
            return np.frombuffer(body, "u1").reshape(-1, 128, 128)
        except OSError as exc:
            code = getattr(exc, "code", None)
            if code == 404:
                response = exc.read(2048)
                if b"<Code>NoSuchKey</Code>" in response:
                    return np.zeros((b + 1 - a, 128, 128), "u1")
                block = sparse_chunk(url)
                if block is None:
                    return np.zeros((b + 1 - a, 128, 128), "u1")
                return block[a : b + 1]
            if trial == 5 or code in (401, 403):
                raise
            time.sleep(min(44, 7 * 2**trial))


def profiles(cache, data, source, workers=2, online=False):
    key, shape = GRID[source]
    uri = BUCKET + key + "/"
    ids, i, j, x = sampling(data, source)
    serial = hashlib.sha256(np.round(x, 4).astype("<f8").tobytes()).hexdigest()[:16]
    dest = Path(cache) / (source + "-" + serial)
    dest.mkdir(exist_ok=True, parents=True)
    jobs = list(split(x))
    result = np.zeros(len(x), dtype="f")

    def work(spec):
        c, a, b, idx = spec
        file = dest / ("_".join(map(str, (*c, a, b))) + ".npy")
        if file.is_file():
            part = np.load(file, allow_pickle=False)
            if part.shape != (len(idx),) or not np.isfinite(part).all():
                raise ValueError("Check cache")
            return idx, part
        if not online:
            raise FileNotFoundError(file)
        block = read_range(uri + "/".join(map(str, c)), a, b)
        pos = x[idx] - 128 * np.array(c)
        pos[:, 0] -= a
        part = ndi.map_coordinates(block, pos.T, order=1, mode="grid-constant", output=np.float32)
        tmp = file.with_suffix(".wip.npy")
        np.save(tmp, part, allow_pickle=False)
        tmp.replace(file)
        return idx, part

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for start in range(0, len(jobs), 20):
            for idx, part in pool.map(work, jobs[start : start + 20]):
                result[idx] += part
            if (start + 20) % 200 == 0:
                print(source, start + 20, len(jobs), flush=True, file=sys.stderr)
    r = np.zeros((len(ids), len(X)), dtype="f")
    r[i, j] = result
    if not np.isfinite(result).all() or result.min() < 0 or result.max() > 255.001:
        raise ValueError("Scale")
    return ids, r


def geometry(data):
    lo, hi, z = data["lo"], data["hi"], data["prop"]

    def section(m):
        return dict(
            rays=int(m.sum()),
            present=int(np.isfinite(z[m]).sum()),
            close2=int((np.abs(z[m]) <= 2).sum()),
            close4=int((np.abs(z[m]) <= 4).sum()),
            mid2=int((np.abs((lo[m] + hi[m]) / 2) <= 2).sum()),
        )

    return dict(
        valid=len(lo),
        meeting45=int(np.isfinite(lo).sum()),
        near45=section(np.abs(lo) <= 4),
        apart=section(data["selected"]),
        bracketed=section(data["core"]),
    )


def evidence(data, ids, values, cut=65):
    """Bit 0 marks support for public 46, bit 1 support for the proposal."""
    a = data["lo"][ids]
    span = data["hi"][ids] - a
    proposal = data["prop"][ids] - a
    valid = ((values > 0) | (X[None, :] < 0) | (X[None, :] > span[:, None])).all(axis=1)
    peak = ridges(values, span, X, cut)
    yes = np.zeros((len(data["p"]), 5), bool)
    yes[ids] = np.column_stack(
        [
            valid,
            hits(-a, peak, X, 4),
            hits(proposal, peak, X, 4),
            hits(span * 0.5, peak, X, 4),
            peak.any(1),
        ]
    )
    return yes


def types(state):
    return state[:, 1].astype(int) + 2 * state[:, 2].astype(int)


GROUPS = ["within_2", "over_2_to_8", "over_8"]


def band(data):
    gap = np.abs(data["prop"])
    return np.where(gap <= 2, 0, np.where(gap <= 8, 1, 2))


def counts(data, state):
    out = {}
    for i, name in enumerate(GROUPS):
        k = state[:, 0] & (band(data) == i)
        n = np.bincount(types(state)[k], minlength=4)
        out[name] = dict(
            total=int(k.sum()),
            neither=int(n[0]),
            w46_only=int(n[1]),
            proposal_only=int(n[2]),
            both=int(n[3]),
            midpoint=int(state[k, 3].sum()),
            any_ridge=int(state[k, 4].sum()),
        )
    return out


def cross(data, left, right):
    out = {}
    for i, name in enumerate(GROUPS):
        k = left[:, 0] & right[:, 0] & (band(data) == i)
        code = 4 * types(left)[k] + types(right)[k]
        out[name] = np.bincount(code, minlength=16).reshape(4, 4).tolist()
    return out


def report(data, raw):
    res = dict(geometry=geometry(data), in_bounds={k: len(v[0]) for k, v in raw.items()})
    for cut in (50, 65, 80):
        fields = {k: evidence(data, *v, cut) for k, v in raw.items()}
        s = {k: counts(data, v) for k, v in fields.items()}
        if len(fields) == 2:
            s["native_by_fine"] = cross(data, fields["native"], fields["fine"])
        res[str(cut)] = s
    return res


def review(data, traces, folder, count=20):
    """Provide one pair of review marks per connected disagreement group."""
    import csv
    import uuid

    valid = (band(data) == 2) & traces["native"][:, 0] & traces["fine"][:, 0]
    active = np.flatnonzero(valid)
    if not len(active):
        raise ValueError("No disagreements with both CT profiles available")
    coords = data["index"]
    order = 4 * types(traces["native"]) + types(traces["fine"])
    shape = tuple(coords.max(0) + 1)
    groups = []
    for code in np.unique(order[active]):
        ids = active[order[active] == code]
        binary = np.zeros(shape, bool)
        binary[tuple(coords[ids].T)] = True
        component, n = ndi.label(binary)
        labels = component[tuple(coords[ids].T)]
        for label in range(1, n + 1):
            members = ids[labels == label]
            xy = coords[members]
            center = xy.mean(0)
            anchor = members[np.argmin(np.sum((xy - center) ** 2, axis=1))]
            groups.append((len(members), int(code), int(anchor)))
    groups.sort(key=lambda t: (-t[0], t[1], t[2]))
    names = ("neither", "w046", "proposal", "both")
    points = [{}, {}]
    folder.mkdir(parents=True, exist_ok=False)
    with (folder / "pairs.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "rank",
                "size",
                "native_support",
                "fine_support",
                "distance_voxels",
                "w046_x",
                "w046_y",
                "w046_z",
                "proposal_x",
                "proposal_y",
                "proposal_z",
            ]
        )
        for rank, (size, code, index) in enumerate(groups[:count], 1):
            a = data["p"][index].astype(float)
            b = a + data["d"][index] * data["prop"][index]
            writer.writerow(
                [rank, size, names[code // 4], names[code % 4], np.linalg.norm(b - a), *a, *b]
            )
            for i, vector in enumerate((a, b)):
                points[i][str(rank)] = dict(p=vector.tolist(), creation_time=0, wind_a=None)
    sets = {}
    for i, (name, color) in enumerate(
        [("PHerc. 139 w046", [0.18, 0.70, 1.0]), ("PHerc. 139 proposal", [1.0, 0.58, 0.08])]
    ):
        sets[str(i + 1)] = dict(
            uuid=str(uuid.uuid4()),
            name=name,
            color=color,
            points=points[i],
            metadata=dict(winding_is_absolute=False),
        )
    doc = dict(vc_pointcollections_json_version="1", collections=sets)
    (folder / "pairs.json").write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
    return dict(
        groups=len(groups),
        pairs=len(points[0]),
        eligible=len(active),
        represented=sum(g[0] for g in groups[:count]),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument(
        "--fetch", action="store_true", help="Fetch missing public inputs and byte ranges"
    )
    parser.add_argument("--source", choices=["geometry", "native", "fine", "both"], default="both")
    parser.add_argument("--workers", type=int, choices=range(1, 9), default=2)
    parser.add_argument(
        "--review", type=Path, help="New folder for paired VC3D marks from both scans"
    )
    args = parser.parse_args()
    if args.review and (args.source != "both" or args.review.exists()):
        parser.error("--review requires both scans and a new output directory")
    args.cache.mkdir(parents=True, exist_ok=True)
    data = positions(args.cache, args.fetch)
    if args.source == "geometry":
        print(json.dumps(geometry(data)))
        return
    raw = {
        k: profiles(args.cache, data, k, args.workers, args.fetch)
        for k in GRID
        if args.source in {k, "both"}
    }
    result = report(data, raw)
    if args.review:
        traces = {k: evidence(data, *v) for k, v in raw.items()}
        result["review"] = review(data, traces, args.review)
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
