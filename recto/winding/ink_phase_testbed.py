# SPDX-License-Identifier: MIT
"""Same public HTC682 panels, one mark each, fixed Reader V4 scores."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
from urllib.request import urlopen
import numpy as np
from . import ink_phase as phase, ink_tie_testbed as lab
from .ink_phase import span, tie, slope
from .ink_tie_testbed import trial, ink_reread

BASE = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
ACQUISITIONS = {"PHerc0500P2": "20250820143440", "PHerc0841": "20250821151531"}


def m7_reader(name, root, online):
    import numcodecs

    acq = ACQUISITIONS[name]
    if trial.PANEL[name][0][:14] != acq:
        raise ValueError("Check acquisition")
    url = (
        BASE
        + name
        + "/representations/predictions/surfaces/"
        + acq
        + "-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/"
    )
    dest = root / (name + "-M7")

    def fetch(k):
        path = dest / k.replace("/", "_")
        if path.is_file() or not online:
            return path.read_bytes()
        dest.mkdir(exist_ok=True, parents=True)
        for attempt in range(3):
            try:
                with urlopen(url + k, timeout=60) as f:
                    data = f.read(8_000_001)
                if len(data) > 8_000_000:
                    raise ValueError("Invalid M7 response")
                with NamedTemporaryFile(dir=dest, delete=False) as f:
                    f.write(data)
                Path(f.name).replace(path)
                return data
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2)

    m = json.loads(fetch(".zarray"))
    if (
        m["chunks"] != [192] * 3
        or m["dtype"] != "|u1"
        or m["order"] != "C"
        or m.get("dimension_separator") != "/"
        or m["compressor"]["id"] != "blosc"
        or m.get("filters")
    ):
        raise ValueError("Expected the public Blosc-compressed M7 volume")

    def region(start, end):
        if (start < 0).any() or (end > np.asarray(m["shape"])).any():
            raise ValueError("M7 outside native acquisition")
        lo = start // 192
        hi = (end - 1) // 192
        out = np.zeros(tuple(end - start), dtype="u1")
        sums = hashlib.sha256()
        zeros = 0
        for offset in np.ndindex(*(hi - lo + 1)):
            b = lo + offset
            compressed = fetch("/".join(map(str, b)))
            codec = numcodecs.get_codec(m["compressor"])
            block = np.frombuffer(codec.decode(compressed), "u1").reshape((192,) * 3)
            l = np.maximum(start, b * 192)
            h = np.minimum(end, (b + 1) * 192)

            def window(v):
                return tuple(slice(x, y) for x, y in zip(l - v, h - v))

            out[window(start)] = block[window(b * 192)]
            sums.update(hashlib.sha256(block).digest())
            zeros += int(block.max() == 0)
        region.info = dict(blocks=int(np.prod(hi - lo + 1)), zero_blocks=zeros, digest=sums.hexdigest())
        return out

    return region


def setup(name, cache, online):
    row = trial.record(cache / "panels", name, online)
    cases = list(trial.base.panel_cases(row))
    origins = np.stack([o for _, o, _, _ in cases])
    vol = trial.scan(cache, name, online)

    def get(o):
        return trial.readcube(vol, o)

    obj = span.Span(origins, [span.tile(get(o)) for o in origins])
    tensor = slope.pack(obj, lambda i: slope.tensor(get(origins[i])))
    index = np.concatenate([ix for _, _, ix, _ in cases])
    if len(index) != len(np.unique(index)):
        raise ValueError("Repeated reference position")
    owner = np.concatenate([np.full(len(ix), j) for j, _, ix, _ in cases])
    q = row["xyz"][row["known"]][index, ::-1].astype(float) - obj.base
    return obj, tensor, row, index, owner, q, q[lab.pick(q, 1)], get


def starter(obj, tensor, marks):
    return slope.refine(obj, tie.solve(obj, marks), marks, tensor)[0]


def fitted(obj, mesh, marks, get, m7):
    points, meta = phase.refine(obj, mesh, marks, get, m7)
    if m7 is not None:
        meta["m7"] = m7.info
    return points, meta


def score(name, data, weights, m7, *, export=None, shift=0):
    obj, tensor, row, index, owner, q, central, get = data
    marks = central + shift * obj.ax[2]
    y = row["label"][row["known"]][index].astype(bool)
    result = dict(
        panel=name, cells=len(index), ink=int(y.sum()), tiles=len(obj.origins), shift=shift, methods={}
    )
    far = ((q - marks[0]) ** 2).sum(1) >= 64**2
    first = None
    for method in ["slope", "ct", "m7"] if m7 is not None else ["slope", "ct"]:
        try:
            if first is None:
                first = starter(obj, tensor, marks)
            if method == "slope":
                mesh = first
                info = {}
            else:
                mesh, info = fitted(obj, first, marks, get, m7 if method == "m7" else None)
        except ValueError as exc:
            info = dict(failure=str(exc))
            d, p = np.full(len(index), np.inf), np.zeros(len(index))
        else:
            info.update(span.describe(mesh))
            info["max_mark_error"] = float(tie.residual(mesh, tie.chart(obj, marks)[1], marks).max())
            block, ok = obj.cut(mesh, get)
            prob = span.read(block, ok, weights) if weights is not None else np.zeros_like(ok, "f")
            d, p = trial.base.measure(obj, mesh, prob, ok, q)
            if export is not None:
                export.mkdir(parents=True, exist_ok=True)
                span.export(export / (method + ".tifxyz"), mesh, obj.base, trial.PANEL[name][0][:14])
        r = lab.score(row, index, owner, y, d, p, trial.PITCH[name], far)
        r["beyond8"] = int((d > 8).sum())
        if weights is None:
            del r["far"]["ap_reached"]
            for v in r["metrics"].values():
                del v["ap_reached"]
        result["methods"][method] = dict(mesh=info, **r)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", type=Path)
    source.add_argument("--offline", type=Path)
    p.add_argument("--v4", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--export", action="store_true")
    p.add_argument("--jitter", action="store_true", help="Also score shifted marks, geometry only")
    p.add_argument("--panel", choices=list(trial.PITCH), action="append")
    a = p.parse_args()
    cache = a.fetch or a.offline
    online = a.fetch is not None
    model = ink_reread.v4(a.v4, online, a.threads)
    a.out.mkdir(parents=True, exist_ok=True)
    for name in a.panel or list(trial.PITCH):
        data = setup(name, cache, online)
        m7 = m7_reader(name, cache, online) if name in ACQUISITIONS else None
        for shift in [0, -4, -2, 2, 4] if a.jitter else [0]:
            tag = name + (f"{shift:+d}" if shift else "")
            path = a.out / (tag + ".json")
            if path.exists():
                raise FileExistsError(path)
            r = score(
                name,
                data,
                model if shift == 0 else None,
                m7,
                shift=shift,
                export=a.out / tag if a.export else None,
            )
            with path.open("x") as f:
                json.dump(r, f, indent=2, allow_nan=False)
            print(tag, {k: v["metrics"]["4"] for k, v in r["methods"].items()}, flush=True)


if __name__ == "__main__":
    main()
