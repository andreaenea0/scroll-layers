# SPDX-License-Identifier: MIT
"""Same simulated marks and readout for integrated depth and direct interpolation."""
import argparse
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from . import ink_tie as tie, ink_span as span, ink_reread
from . import ink_span_testbed as trial


def pick(q, count):
    """Nested sparse simulated marks. Use physical distances only."""
    if count < 1 or len(q) < count:
        raise ValueError("Invalid mark count")
    ids = [int(np.argmin(((q - q.mean(0)) ** 2).sum(1)))]
    d = ((q - q[ids[0]]) ** 2).sum(1)
    while len(ids) < count:
        if len(ids) == 2:
            # Put the third mark away from the first line to span two directions.
            a = q - q[ids[0]]
            axis = a[ids[1]]
            transverse = (a ** 2).sum(1) - (a @ axis) ** 2 / (axis @ axis)
            k = int(transverse.argmax())
        else:
            k = int(d.argmax())
        ids.append(k)
        d = np.minimum(d, ((q - q[k]) ** 2).sum(1))
    return np.array(ids)


def score(row, index, owner, y, d, p, pitch, far):
    return dict(
        metrics=trial.evaluate(row, index, owner, d, p, pitch),
        far=dict(n=int(far.sum()), ink=int(y[far].sum()), hits=int((d[far] <= 4).sum()),
                 positive=int(((d[far] <= 4) & y[far]).sum()),
                 ap_reached=trial.base.ap_reached(y[far], p[far], d[far] <= 4)),
    )


def compare(args, name):
    online = bool(args.fetch)
    cache = args.fetch or args.offline
    row = trial.record(cache / "panels", name, online)
    cases = list(trial.base.panel_cases(row))
    origins = np.stack([o for _, o, _, _ in cases])
    index = np.concatenate([ix for _, _, ix, _ in cases])
    owner = np.concatenate([np.full(len(ix), i) for i, _, ix, _ in cases])
    if len(index) != len(np.unique(index)):
        raise ValueError("Repeated reference position")
    pitch = trial.PITCH[name]
    data = trial.scan(cache, name, online)

    def get(o):
        return trial.readcube(data, o)

    features = trial.cache_tiles(args.source, args.span / "tiles", name, cases, get)
    # Discard all ink locations and votes before fitting the surfaces.
    obj = span.Span(origins, [dict(axis=x["axis"], normal=x["normal"]) for x in features])
    q = row["xyz"][row["known"]][index, ::-1].astype(float) - obj.base
    ids = pick(q, 12)
    y = row["label"][row["known"]][index].astype(bool)
    root = args.output / name
    root.mkdir(exist_ok=True, parents=True)
    model = None
    methods = {}
    if args.slope:
        from . import ink_slope
        vol = ink_slope.pack(obj, lambda i: ink_slope.tensor(get(origins[i])))
    for k in (6, 3, 12):
        marks = q[ids[:k]]
        far = np.ones(len(q), bool)
        for mark in marks:
            far &= np.sum((q - mark)**2, axis=1) >= 64**2
        for method in (("slope",) if args.slope else ("depth", "direct")):
            key = method + str(k)
            file = root / (key + ".json")
            if file.exists():
                methods[key] = json.loads(file.read_text())
                continue
            try:
                mesh = tie.solve(obj, marks, direct=(method == "direct"))
                if args.slope:
                    mesh, change = ink_slope.refine(obj, mesh, marks, vol)
            except ValueError as exc:
                info = dict(failure=str(exc), quads=0, components=0)
                d, p = np.full(len(q), np.inf), np.zeros(len(q))
            else:
                info = span.describe(mesh)
                if args.slope:
                    info['normal_refinement'] = change
                seeds = tie.chart(obj, marks)[1]
                err = tie.residual(mesh, seeds, marks)
                info["max_mark_error"] = float(err.max())
                if model is None:
                    model = ink_reread.v4(args.v4, online, args.threads)
                block, ok = obj.cut(mesh, get)
                prob = span.read(block, ok, model)
                d, p = trial.base.measure(obj, mesh, prob, ok, q)
                if args.export and not (root / f"{key}.tifxyz").exists():
                    span.export(root / f"{key}.tifxyz", mesh, obj.base, trial.PANEL[name][0][:14])
            result = dict(mesh=info, **score(row, index, owner, y, d, p, pitch, far))
            methods[key] = result
            with NamedTemporaryFile(mode="w", dir=root, delete=False) as f:
                json.dump(result, f, indent=2, allow_nan=False)
            Path(f.name).replace(file)
            print(name, key, result["metrics"]["4"], flush=True)
    result = dict(panel=name, cells=len(q), ink=int(y.sum()), tiles=len(cases), methods=methods)
    name = "slope-results.json" if args.slope else "results.json"
    (root / name).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="Ink First crops-ridges folder including fields")
    p.add_argument("span", type=Path, help="Ink Span results folder with cached tile tensors")
    p.add_argument("output", type=Path, help="New folder. Reuse only with identical inputs and code")
    p.add_argument("--v4", type=Path, required=True)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", type=Path)
    source.add_argument("--offline", type=Path)
    p.add_argument("--export", action="store_true")
    p.add_argument("--slope", action="store_true", help="Run the CT normal refinement only")
    p.add_argument("--only", choices=tuple(trial.PANEL), nargs="+")
    p.add_argument("--threads", type=int, default=2)
    args = p.parse_args()
    for name in args.only or trial.PANEL:
        compare(args, name)


if __name__ == "__main__":
    main()
