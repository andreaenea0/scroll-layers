"""Evaluate already published winding methods on a common set of ATLAS rays."""

import argparse
import ctypes as C
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from bench import sources
from recto.stack.input import Scan, measure
from recto.winding.data import read_xyz
from recto.winding.physical import crossings
from recto.winding.restore import inputs
from recto.winding.solver import bracket

FIELDS = np.dtype([("depth", "=f8"), ("cosine", "=f8"), ("ray", "=i4"), ("face", "=i4")])


class Collector:
    def __init__(self, p, d, t, *, output=False):
        libname = "output_hits.so" if output else "atlas.so"
        self.lib = C.CDLL(str(Path(__file__).with_name(libname).resolve()))
        lib = self.lib
        ptr, num = C.c_void_p, C.c_int
        lib.create_rays.argtypes = [num, ptr, ptr, ptr]
        lib.create_rays.restype = ptr
        lib.drop_rays.argtypes = [ptr]
        lib.drop_rays.restype = None
        lib.measure_patch.argtypes = [ptr, num, num, ptr, C.POINTER(ptr)]
        lib.measure_patch.restype = num
        p, d, t = [np.ascontiguousarray(m, dtype=np.float64) for m in (p, d, t)]
        if (
            p.shape != d.shape
            or p.shape != (len(t), 3)
            or t.ndim != 1
            or not all(np.isfinite(x).all() for x in (p, d, t))
            or np.any((t <= 0) | (t > 160))
            or not np.allclose(np.linalg.norm(d, axis=1), 1.0, atol=0.00001)
        ):
            raise ValueError("Check rays")
        self.ctx = lib.create_rays(len(t), p.ctypes.data, d.ctypes.data, t.ctypes.data)
        if not self.ctx:
            raise MemoryError("Failed to index rays")

    def read(self, q):
        q = np.ascontiguousarray(q, dtype=np.float64)
        if (
            self.ctx is None
            or q.ndim != 3
            or q.shape[-1] != 3
            or q.size > 50000000
            or not np.isfinite(q).all()
        ):
            raise ValueError("Check patch")
        addr = C.c_void_p()
        n = self.lib.measure_patch(self.ctx, *q.shape[:2], q.ctypes.data, C.byref(addr))
        if n < 0:
            raise RuntimeError("Patch intersection failed")
        if not n:
            return np.empty(0, dtype=FIELDS)
        return np.frombuffer(C.string_at(addr, n * FIELDS.itemsize), dtype=FIELDS)

    def close(self):
        if self.ctx:
            self.lib.drop_rays(self.ctx)
        self.ctx = None


def test():
    # A shared edge can report two faces. A ray crossing a fold can have different depths.
    yy, xx = np.indices((4, 4))
    q = np.stack((10 + xx * 3, 11 + yy * 3, 15.0 + 0.2 * xx - 0.3 * yy), axis=-1)
    p = np.asarray(
        [
            [10.5, 12, 5],
            [16, 17, 5],
            [18.8, 19.5, 5],
            [20, 12, 5],
            [18.2, 12.2, 5],
            [11.3, 17.1, 5],
            [12.6, 14.4, 5],
        ]
    )
    d = np.zeros_like(p)
    d[:, 2] = 1.0
    t = np.full(len(p), 30.0)
    g = Collector(p, d, t)
    base = crossings(p, d, t, q)
    a = g.read(q)
    assert np.array_equal(np.unique(a["ray"]), np.flatnonzero(np.isfinite(base)))
    assert np.allclose(a["depth"], base[a["ray"]], atol=1.0e-6)
    assert np.min(np.abs(a["cosine"])) > 0.95
    q2 = q.copy()
    q2[:, :, 2] += 8.0
    whole = np.concatenate([q, np.full((1, 4, 3), -1.0), q2[::-1]], axis=0)
    b = g.read(whole)
    for j in np.flatnonzero(np.isfinite(base)):
        r = b[b["ray"] == j]
        assert np.allclose(np.unique(r["depth"].round(6)), [base[j], base[j] + 8.0], atol=1.0e-6)
        assert np.min(r["cosine"]) < 0 < np.max(r["cosine"])
    assert not len(g.read(q * 3.0))
    g.close()


def rayset(data, lo):
    f = bracket(data.grid(lo)[0], data.grid(lo + 2)[0])
    active = f["ok"] & (f["span"] > 4) & (f["span"] < 80)
    return dict(
        p=f["Q"][active].astype(float),
        d=f["N"][active].astype(float),
        t=f["span"][active].astype(float),
        active=active,
    )


def inventory(data, lows, cases):
    sets = {j: rayset(data, j) for j in lows}
    tools = {k: Collector(v["p"], v["d"], v["t"]) for k, v in sets.items()}
    counters = {k: [] for k in lows}
    sources = 0
    for part, row, meta, q in cases:
        key = meta["scan"].split(".com/", 1)[1]
        if key != data.keys["raw"] + "/0":
            raise ValueError("Frame mismatch")
        sources += 1
        for k, g in tools.items():
            a = g.read(q)
            if len(a):
                records = np.rec.fromarrays(
                    [
                        a["ray"],
                        a["depth"],
                        a["cosine"],
                        np.full(len(a), part * 1000 + row, np.int32),
                    ],
                    names="ray,z,cos,patch",
                )
                counters[k].append(records)
    for k, g in tools.items():
        g.close()
    out = {}
    for k, parts in counters.items():
        b = sets[k]
        tt = b["t"]
        hits = (
            np.concatenate(parts)
            if parts
            else np.empty(0, dtype=[("ray", "i4"), ("z", "f8"), ("cos", "f8"), ("patch", "i4")])
        )
        count = int(len(tt))
        table = dict(
            total_patches=sources,
            patches=len(parts),
            rays=count,
            any=int(len(np.unique(hits["ray"]))),
            intersections=len(hits),
        )
        out[k] = (b, hits, table)
    return out


def distinct(b, hits, clear=6.0, tol=3.0, cosine=0.60):
    r = hits["ray"]
    z = hits["z"]
    n = len(b["t"])
    use = (z >= clear) & (z <= b["t"][r] - clear) & (np.abs(hits["cos"]) >= cosine)
    h = hits[use]
    lo = np.full(n, np.inf)
    hi = np.full(n, -np.inf)
    np.minimum.at(lo, h["ray"], h["z"])
    np.maximum.at(hi, h["ray"], h["z"])
    any = np.isfinite(lo)
    selected = any & ((hi - lo) <= tol)
    depth = np.full(n, np.inf)
    depth[selected] = (hi[selected] + lo[selected]) * 0.5
    rr = h["ray"]
    ids = np.flatnonzero(selected[rr])
    aa = np.zeros(b["active"].shape, bool)
    aa[b["active"]] = selected
    labels, count = label(aa)
    connected = np.bincount(labels.ravel())[1:]
    stats = dict(
        inner=int(any.sum()),
        conflict=int((any & ~selected).sum()),
        unique=int(selected.sum()),
        patches=int(len(np.unique(h["patch"][ids]))),
        components=count,
        largest=int(connected.max(initial=0)),
        cos_positive=int((h["cos"][ids] > 0).sum()),
        cos_negative=int((h["cos"][ids] < 0).sum()),
    )
    return selected, depth, stats


from recto.winding.data import sha
from recto.winding.evaluate import baselines
from recto.winding.solver import restore


def groups(b, h):
    def level(clear):
        m, z, stats = distinct(b, h, clear=clear)
        return dict(mask=m, z=z, report=stats)

    base = level(6.0)
    a = b["active"]
    regs = np.zeros(a.shape, bool)
    regs[a] = base["mask"]
    tags, n = label(regs)
    sizes = np.bincount(tags.ravel(), minlength=n + 1)
    sizes[0] = 0
    use = tags[a]

    def pick(selected):
        return dict(mask=selected, z=base["z"], report=dict(unique=int(selected.sum())))

    return {
        "six": base,
        "four": level(4.0),
        "eight": level(8.0),
        "components": pick(sizes[use] >= 32),
        "largest": pick((use > 0) & (use == sizes.argmax())),
    }


def assess(b, h, surfaces):
    stats = groups(b, h)
    tests = {k: crossings(b["p"], b["d"], b["t"], q) for k, q in surfaces.items()}
    out = {}
    for name, item in stats.items():
        obs = item["mask"]
        z = item["z"][obs]
        metrics = {}
        for method, pred in tests.items():
            error = abs(pred[obs] - z)
            ok = np.isfinite(error)
            metrics[method] = dict(
                available=int(ok.sum()),
                within2=int((error <= 2).sum()),
                within4=int((error <= 4).sum()),
                median=round(float(np.median(error[ok])), 4) if ok.any() else None,
            )
        out[name] = dict(**item["report"], scores=metrics)
    return out


def patches(cache, data, fetch):
    """Stream valid reference grids. Do not rank patches using a candidate."""
    numbers = range(15, 18) if data.number == 1447 else range(5)
    for n in numbers:
        spec = sources._SHARDS[f"data/train-{n:05}-of-00018.parquet"]
        path = sources._obtain(cache, spec, fetch)
        with sources._parquet().ParquetFile(path) as reader:
            meta = reader.read(columns=["scroll", "scan", "3DINK_PRIZE_ALLOWED"]).to_pylist()
            start = 0
            for batch in reader.iter_batches(columns=["x", "y", "z"], batch_size=16):
                for i in range(len(batch)):
                    item = meta[start + i]
                    if item["scroll"] == f"PHerc{data.number:04d}" and item["3DINK_PRIZE_ALLOWED"]:
                        yield n, start + i, item, sources._row_grid(batch, i)
                start += len(batch)


def score_case(v, i, b, h, vc):
    f = measure(v, i, i + 2, 1)[0]
    a = b["active"]
    if not (
        np.array_equal(f["active"], a)
        and np.array_equal(f["Q"][a], b["p"])
        and np.array_equal(f["N"][a], b["d"])
        and np.array_equal(f["span"][a], b["t"])
    ):
        raise ValueError("Mismatched rays")
    q = baselines(f)
    if v.number == 139 and i == 49:
        from recto.winding.regional import alternatives, propose

        side = propose(f)[0]
        q.update(alternatives(f, side))
        q.update(side)
    else:
        q["review"], q["supported"], _ = restore(f)
    if v.number == 1447 and vc is not None:
        for side, j in (("out", i), ("in", i + 2)):
            q["vc_" + side] = read_xyz(vc / f"{j}-{side}-1.tifxyz")
    return dict(scores=assess(b, h, q), sha256={k: sha(x) for k, x in q.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scroll", type=int, choices=(139, 1447))
    parser.add_argument("out", type=Path, help="New JSON report")
    parser.add_argument(
        "--atlas", type=Path, required=True, help="Directory for pinned Parquet shards"
    )
    parser.add_argument("--vc", type=Path, help="One-step controls on PHerc. 1447")
    inputs(parser)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new report")
    test()
    online = args.fetch is not None
    data = Scan(args.scroll, args.fetch or args.offline, online=online, m7=args.m7)
    lows = (58, 60) if args.scroll == 1447 else (45, 49)
    tables = inventory(data, lows, patches(args.atlas, data, online))
    results = {}
    for i, (b, h, t) in tables.items():
        key = f"{args.scroll}-{i}-{i + 2}"
        results[key] = dict(inventory=t, **score_case(data, i, b, h, args.vc))
        print(json.dumps(results[key]["scores"]["six"]), flush=True)
    args.out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
