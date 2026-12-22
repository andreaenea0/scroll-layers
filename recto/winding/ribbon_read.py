# SPDX-License-Identifier: MIT
"""Project two-sided ink scores on a complete flattened graph, including depth controls."""
from pathlib import Path
import numpy as np
from itertools import product
import json, time, hashlib
from . import ribbon_graph as flow, ribbon_flat as flat, ribbon_scan as native
from functools import lru_cache
import sys, contextlib, io, gc

SHIFTS = (0, -12, 12)
DEPTHS = np.arange(20.5, -21, -1)


def origins(n, width=256, stride=160):
    if n < width:
        raise ValueError("Check extent")
    cells = list(range(0, n + 1 - width, stride))
    if cells[-1] != n - width:
        cells.append(n - width)
    return cells


def score(reader, block):
    a = reader(np.ascontiguousarray(block[..., 1:]))
    b = reader(np.ascontiguousarray(block[:, ::-1, 16::-1]))
    return 0.5 * (a + b[:, ::-1])


def read(band, grid, reader, progress=None):
    calls = 0
    values = np.zeros((len(SHIFTS), *grid.shape), "f")
    total = np.zeros(grid.shape, "f")
    seen = np.zeros(grid.shape, "u1")
    ij = np.moveaxis(np.indices((256, 256)), 0, -1)
    w = np.prod(np.minimum(ij + 1, 256 - ij).clip(1, 64) / 64, axis=-1).astype("f")
    for k, (i, j) in enumerate(product(*(origins(n) for n in grid.shape))):
        sl = np.s_[i : i + 256, j : j + 256]
        p, n, ok = grid.at(ij + np.array([i, j]))
        seen[sl] += ok.astype("u1")
        v = band.profiles(p, n, DEPTHS)
        keep = ok & np.isfinite(v).all(-1)
        if not keep.any():
            continue
        # The same CT support must be available to all three comparisons.
        v[~keep] = 0.0
        weight = w * keep
        for t, shift in enumerate(SHIFTS):
            begin = 12 - shift
            block = v[..., begin : begin + 18]
            assert DEPTHS[begin] == shift + 8.5
            m = score(reader, block)
            if m.shape != ij.shape[:2] or not np.isfinite(m).all():
                raise ValueError("Check reader")
            values[t][sl] += m * weight
            calls += 2
        total[sl] += weight
        if progress:
            progress(k, calls)
    keep = total > 0
    values /= np.maximum(total[None], 1.0e-10)
    values[:, ~keep] = np.nan
    counts = dict(calls=calls, sites=int(np.sum(seen > 0)), valid=int(keep.sum()))
    return values, counts


class Band:
    def __init__(self, src):
        self.z, self.x = native.Z0, native.X0
        self.y0 = np.load(src / "y0.npy")
        self.grid = np.empty(self.y0.shape + (2 * native.RADIUS,), dtype="u1")

        self.hashes = {}
        for a, b, y, rows in native.chunks(self.y0):
            i, j = a * 128 - self.z, b * 128 - self.x
            f = src / f"{a}-{b}.npz"
            with np.load(f) as d:
                assert d["first"] == rows[0] and len(rows) == len(d["sha256"])
                for r, sha in zip(rows, d["sha256"]):
                    self.hashes[(a, r, b)] = str(sha)
                self.grid[i : i + 128, j : j + 128, :] = d["raw"]

    def _values(self, q):
        z = q[:, 0] - self.z
        y = q[:, 1]
        x = q[:, 2] - self.x
        a, b, c = self.grid.shape
        ok = (z >= 0) & (z <= a - 1) & (x >= 0) & (x <= b - 1) & np.isfinite(y)
        zi = np.clip(np.floor(z).astype("i4"), 0, a - 2)
        xi = np.clip(np.floor(x).astype("i4"), 0, b - 2)
        yi = np.floor(y).astype("i4")
        zf = np.asarray(z - zi, "f")
        xf = np.asarray(x - xi, "f")
        yf = np.asarray(y - yi, "f")
        result = np.zeros(len(q), "f")
        for i, k in ((0, 1 - zf), (1, zf)):
            for j, l in ((0, 1 - xf), (1, xf)):
                w = k * l
                I = zi + i
                J = xi + j
                t = yi - self.y0[I, J]
                ok &= (w == 0) | ((t >= 0) & ((t < c - 1) | ((t == c - 1) & (yf == 0))))
                np.clip(t, 0, c - 1, out=t)
                h = self.grid[I, J, t]
                m = self.grid[I, J, np.minimum(t + 1, c - 1)]
                result += w * ((1 - yf) * h + yf * m)
        result[~ok] = np.nan
        return result

    def __call__(self, p):
        q = p.reshape(-1, 3)
        v = np.empty(len(q), "f")
        for a in range(0, len(q), 128 * 1024):
            w = q[a : a + 128 * 1024]
            v[a : a + len(w)] = self._values(w)
        return v.reshape(p.shape[:-1])

    def profiles(self, p, axis, d):
        v = np.empty(p.shape[:2] + (len(d),), "f")
        for k in range(0, len(p), 6):
            pa = p[k : k + 6]
            ax = axis if np.ndim(axis) == 1 else axis[k : k + 6, :, None]
            q = pa[:, :, None] + ax * np.asarray(d)[:, None]
            v[k : k + len(pa)] = self(q)
        return v


def check(band):
    rng = np.random.default_rng(42)
    a, b, c = band.grid.shape
    sample = np.stack([rng.integers(0, n, 240) for n in (a - 1, b - 1)], -1)
    z, x = sample.T
    low = band.y0[z, x].astype("i4")
    p = np.stack([z + band.z, low + 28, x + band.x], -1) + rng.random((len(sample), 3))
    direct = []
    for r in p:
        s = np.floor(r).astype(int)
        f = r - s
        total = 0.0
        for i, j, k in np.ndindex(2, 2, 2):
            z = s[0] + i - band.z
            x = s[2] + k - band.x
            y = s[1] + j - band.y0[z, x]
            assert 0 <= y < c
            total += float(band.grid[z, x, y]) * np.prod(np.where([i, j, k], f, 1 - f))
        direct.append(total)
    assert np.max(abs(band(p) - direct)) < 5e-5
    assert np.isnan(band(np.array([[0, 0, 0], [band.z, 0, band.x]]))).all()
    return float(np.max(abs(band(p) - direct)))


def load_model(target):
    from . import ink_argus as core

    t = core.torch
    t.set_num_threads(1)
    t.set_num_interop_threads(1)
    with target.open("rb") as f:
        assert (
            hashlib.file_digest(f, "sha256").hexdigest()
            == "2d887d2bffaadcefae1507bea269e04e1e79c47a6320cce6071d701b4089bbe3"
        )
    state = t.load(target, weights_only=True, map_location="cpu", mmap=True)
    config = core.InkConfig.from_mapping({k: v for k, v in state["config"].items() if k != "loss"})
    with contextlib.redirect_stdout(io.StringIO()):
        net = core.make_model(config)
        # Keep the original loader's conversions when a checkpoint dtype differs.
        dst = net.state_dict()
        target_state = {k: v.to(dtype=dst[k].dtype) for k, v in state["model"].items()}
        del dst
        net.load_state_dict(target_state, strict=True, assign=True)
        wrapped = core.TargetModel(
            net.eval(), input_pad_depth_to=getattr(config.model, "input_pad_depth_to", None)
        ).eval()
    return lambda x: core.apply(wrapped, x)


class LocalBand:
    def __init__(self, src):
        self.src = src
        self.origin = np.load(src / "y0.npy")
        self.hashes = {}
        for i, j, y, rows in native.chunks(self.origin):
            with np.load(src / f"{i}-{j}.npz") as f:
                assert f["first"] == rows[0] and len(rows) == len(f["sha256"])
                for r, sha in zip(rows, f["sha256"]):
                    self.hashes[(i, r, j)] = str(sha)
        assert len(self.hashes) == 486

    @lru_cache(maxsize=12)
    def block(self, z, x):
        with np.load(self.src / f"{z}-{x}.npz") as f:
            return f["raw"]

    def profiles(self, p, n, d):
        low, high = np.min(p, axis=(0, 1)), np.max(p, axis=(0, 1))
        z0 = max(native.Z0 // 128, int(np.floor((low[0] - 23) / 128)))
        z1 = min(native.Z1 // 128, int(np.ceil((high[0] + 23) / 128)))
        x0 = max(native.X0 // 128, int(np.floor((low[2] - 23) / 128)))
        x1 = min(native.X1 // 128, int(np.ceil((high[2] + 23) / 128)))
        vol = object.__new__(Band)
        vol.z = z0 * 128
        vol.x = x0 * 128
        vol.y0 = self.origin[
            vol.z - native.Z0 : z1 * 128 - native.Z0, vol.x - native.X0 : x1 * 128 - native.X0
        ]
        vol.grid = np.empty((*vol.y0.shape, 2 * native.RADIUS), "u1")
        for z in range(z0, z1):
            for x in range(x0, x1):
                i, j = (z - z0) * 128, (x - x0) * 128
                vol.grid[i : i + 128, j : j + 128] = self.block(z, x)
        return vol.profiles(p, n, d)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("Supply work, native cache, Argus v3 checkpoint and new output .npz")
    work, path, weights, output = map(Path, sys.argv[1:])
    hfile = work / "graph.npy"
    cfg = json.loads((work / "mid5.json").read_text())
    if output.exists():
        raise FileExistsError(output)
    src = LocalBand(path)
    h = np.load(hfile)
    expected = native.origin(np.load(work / "envelope.npy"), cfg)
    if not np.array_equal(expected, src.origin):
        raise ValueError("Check band origin")
    frame = flow.Frame(cfg, 4)
    t = time.monotonic()
    grid = flat.Map(frame, h)
    quality = grid.audit()
    digest = hashlib.sha256("".join(src.hashes[k] for k in sorted(src.hashes)).encode()).hexdigest()
    a = Band(path)
    err = check(a)
    for i, j in [(0, 0), (512, 1990), (856, 3512)]:
        ij = np.moveaxis(np.indices((56, 56)), 0, -1) + np.array([i, j])
        p, n, ok = grid.at(ij)
        x = src.profiles(p, n, DEPTHS)
        y = a.profiles(p, n, DEPTHS)
        assert np.array_equal(x, y, equal_nan=True)
    del a, x, y
    gc.collect()
    print("trilinear and local copy OK", err, digest, quality, flush=True)
    fn = load_model(weights)

    def progress(k, calls):
        if k % 10 == 0:
            print("tile", k, calls, round(time.monotonic() - t, 1), flush=True)

    values, summary = read(src, grid, fn, progress)
    summary.update(
        flat=quality,
        blocks=len(src.hashes),
        block_digest=digest,
        check=err,
        seconds=time.monotonic() - t,
        graph=hashlib.sha256(h.tobytes()).hexdigest(),
    )
    print(json.dumps(summary, allow_nan=False), flush=True)
    with output.with_suffix(".partial").open("xb") as f:
        np.savez_compressed(
            f, values=values, shifts=SHIFTS, graph=h, summary=json.dumps(summary, allow_nan=False)
        )
    output.with_suffix(".partial").replace(output)
