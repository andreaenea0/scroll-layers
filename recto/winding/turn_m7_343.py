# SPDX-License-Identifier: MIT
"""Disjoint native slabs beside the PHerc. 343 development window."""
from pathlib import Path
import cv2, numpy as np
from itertools import product
import sys, json, time, hashlib
from recto.winding import turn_axis_343 as bench, turn_m7, turn_axis
from recto.winding import carry, geodesic, folio, folio_211, folio_transfer, turn_211
from recto.winding.turn_m7_343_data import keys, m7data

BOX = bench.BOX
LOW = (10016, 10528)
COLS = np.arange(328 * 5, 12 * 5 - 1, -1) / 5.0


class Raw:
    """Read full XY slabs in native coordinates from a complete rectangular cache."""

    shape = (17998, 8595, 8595)

    def __init__(self, path, z0, expected=None):
        self.z0 = z0
        self.files = {k: path.joinpath(*map(str, k)) for k in keys(z0, 128)}
        digest = hashlib.sha256()
        for file in self.files.values():
            if file.stat().st_size != 128**3:
                raise ValueError(f"Expected 128 cubed uncompressed bytes in {file}")
            digest.update(file.read_bytes())
        self.sha256 = digest.hexdigest()
        if expected is not None and self.sha256 != expected:
            raise ValueError("PHerc. 343 raw block digest mismatch")

    def __getitem__(self, key):
        z, y, x = key
        if (x.start, y.start, x.stop, y.stop) != BOX or any(s.step for s in key):
            raise ValueError("Expected the complete XY field of view")
        if not self.z0 - 32 <= z.start < z.stop <= self.z0 + 224:
            raise ValueError("Outside PHerc. 343 Z window")
        out = np.empty((z.stop - z.start, y.stop - y.start, x.stop - x.start), dtype="u1")
        for iz in range(z.start // 128, (z.stop - 1) // 128 + 1):
            lo = max(z.start, iz * 128)
            hi = min(z.stop, (iz + 1) * 128)
            for iy, ix in product(range(26, 41), range(30, 48)):
                data = np.fromfile(
                    self.files[iz, iy, ix],
                    dtype="u1",
                    count=(hi - lo) * 128**2,
                    offset=(lo - iz * 128) * 128**2,
                )
                j, i = iy * 128 - y.start, ix * 128 - x.start
                out[lo - z.start : hi - z.start, j : j + 128, i : i + 128] = data.reshape(-1, 128, 128)
        return out


def reference(folder, zs):
    mesh = np.stack([folio_211.checked(folder / k, h) for k, h in bench.HASHES.items()], -1)[::-1]
    a, b = mesh[:-1], mesh[1:]
    out = []
    for z in zs:
        i, j = np.where((a[:, :, 2] > 0) & (a[:, :, 2] <= z) & (b[:, :, 2] > z))
        ok = np.bincount(j, minlength=mesh.shape[1])[j] == 1
        i, j = i[ok], j[ok]
        x, y = a[i, j], b[i, j]
        f = (float(z) - x[:, 2]) / (y[:, 2] - x[:, 2])
        q = np.full((mesh.shape[1], 2), np.nan)
        q[j] = (x + f[:, None] * (y - x))[:, :2]
        out.append(np.stack([np.interp(COLS, np.arange(len(q)), v) for v in q.T], -1))
    return np.stack(out)


def evaluate(ref, window, rows, fn):
    z = window.zs[list(rows)]
    xyz = np.column_stack((ref[list(rows), [0, -1]], z))
    if not np.isfinite(xyz).all():
        raise ValueError("Check endpoint support")
    ok = np.isfinite(ref).all(-1)
    away = ok & (abs(window.zs[:, None] - z) >= 40).all(axis=1)[:, None]
    n = int(away.sum())
    record = dict(n=n, hits=[0, 0, 0], status="failed")
    try:
        g, info = fn(xyz)
        flags = {k: info[k] for k in bench.FLAGS}
        record.update(
            flags=flags,
            **{
                k: info[k]
                for k in (
                    "side",
                    "pitch",
                    "center",
                    "strength",
                    "max_mark_error",
                    "area_voxels2",
                    "shape",
                )
            },
        )
        delta = turn_211.CENTER - bench.CENTER
        ds = np.full(ok.shape, np.nan)
        for i, k in enumerate(ok):
            ds[i, k] = turn_211.correspondence(ref[i, k] + delta, g[i, :, :2].astype(float) + delta)[1]
        record.update(all=folio_transfer.summary(ds, ok), away=folio_transfer.summary(ds, away))
        if any(flags.values()):
            record["status"] = "flagged"
        else:
            record.update(status="ok", hits=record["away"]["hits"])
    except ValueError as exc:
        record["failure"] = str(exc)
    return record


def prepare(data, z0):
    root = data / str(z0)
    if z0 not in LOW:
        raise ValueError("Expected one of the two test slabs")
    zs = z0 + 4 * np.arange(49)
    raw = Raw(root / "raw", z0)
    origin = np.asarray(BOX).reshape(2, 2).mean(0)
    window = folio.Window(raw, origin[None, None], zs, BOX, slab=12)
    velocity = carry.motion(window)
    charts = geodesic.field(window, velocity, 24)
    scores, digest = m7data(root, z0)
    mid = scores[[49, 50, 24, 51, 52]].mean(0, dtype="f") / 255
    gain = turn_m7.transport(scores[:49], velocity)
    return (
        window,
        velocity,
        charts,
        scores[:49],
        mid,
        gain,
        dict(z0=z0, raw_sha256=raw.sha256, m7_sha256=digest),
    )


def replay(data, mesh, z0):
    w, v, ch, ms, m, t, report = prepare(data, z0)
    ref = reference(mesh, w.zs)
    report.update(
        reference_available=int(np.isfinite(ref).all(-1).sum()),
        reference_total=int(np.prod(ref.shape[:2])),
    )
    cases = []
    for name, pair in bench.CASES:
        case = dict(name=name, rows=pair)

        def run(p, ordered):
            return turn_m7.fit(w, v, ch, p, ms, m, t, ordered)

        variants = dict(
            axis=lambda p: turn_axis.fit(w, v, ch, p),
            pilot=lambda p: run(p, False),
            joint=lambda p: run(p, True),
        )
        for key, fn in variants.items():
            begin = time.monotonic()
            case[key] = evaluate(ref, w, pair, fn)
            case[key]["seconds"] = time.monotonic() - begin
        cases.append(case)
    report["cases"] = cases
    report["summary"] = {k: bench.summarize(cases, k) for k in variants}
    return report


if __name__ == "__main__":
    cv2.setNumThreads(1)
    for z0 in LOW:
        print(json.dumps(replay(Path(sys.argv[1]), Path(sys.argv[2]), z0), allow_nan=False), flush=True)
