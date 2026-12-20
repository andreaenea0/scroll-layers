"""Compare triangles on new sub-grid rays selected without using the predictions."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.stack.atlas_eval import Collector, distinct, patches, rayset
from recto.stack.input import Scan, measure
from recto.stack.ridge import STEP, describe_mesh, divide, refine, seed
from recto.winding.data import sha
from recto.winding.evaluate import baselines, one_way
from recto.winding.physical import crossings
from recto.winding.restore import inputs
from recto.winding.solver import bracket, grid, prune, unit

CASES = [
    24,
    25,
    26,
    27,
    28,
    29,
    30,
    31,
    32,
    33,
    34,
    35,
    36,
    37,
    38,
    39,
    40,
    43,
    44,
    47,
    48,
    49,
    51,
    52,
    53,
    54,
    55,
    56,
    57,
    58,
]
DEVELOPMENT = {139: (46, 50), 1447: (59, 61)}
HITS = [("ray", "i4"), ("z", "f8"), ("cos", "f8"), ("patch", "i4")]


def dense_rays(f):
    """Subdivide the lower and upper flank positions along the same diagonal."""
    valid = f["active"]
    lower = grid(valid, f["Q"][valid], -1)
    upper = np.where(valid[..., None], f["Q"] + f["N"] * f["span"][..., None], -1)
    active, p, _ = divide(lower, f["N"])
    _, b, _ = divide(upper, f["N"])
    p = p.astype(float)
    uv = b.astype(float) - p
    t = np.linalg.norm(uv, axis=1)
    ok = (t > 4) & (t < 80)
    active[active] = ok
    return dict(p=p[ok], d=unit(uv[ok]), t=t[ok], active=active)


def envelope(v, mid):
    f = bracket(v.grid(mid - 1)[0], v.grid(mid + 1)[0])
    f["active"] = f["ok"] & (f["span"] > 4) & (f["span"] < 80)
    return dense_rays(f)


def collect(g, source, raw):
    collector = Collector(g["p"], g["d"], g["t"])
    all_hits = []
    total = 0
    try:
        for part, row, meta, q in source:
            if meta["scan"].split(".com/", 1)[1] != raw + "/0" or row >= 1000:
                raise ValueError("Check patch identity and scan")
            total += 1
            a = collector.read(q)
            if len(a):
                out = np.empty(len(a), dtype=HITS)
                out["ray"] = a["ray"]
                out["z"] = a["depth"]
                out["cos"] = a["cosine"]
                out["patch"] = 1000 * part + row
                all_hits.append(out)
    finally:
        collector.close()
    return np.concatenate(all_hits) if all_hits else np.empty(0, dtype=HITS), total


def exclude(v, source):
    """Withhold entire ATLAS patches touching either development interval."""
    ids = set()
    for i in DEVELOPMENT[v.number]:
        for g in (rayset(v, i - 1), envelope(v, i)):
            h, _ = collect(g, source(), v.keys["raw"])
            ids.update(np.unique(h["patch"]).tolist())
    return sorted(ids)


def targets(g, h, excluded=None):
    original = h
    if excluded:
        h = h[~np.isin(h["patch"], excluded)]
    use, depth, stats = distinct(g, h)
    interior = np.ones_like(g["active"], bool)
    interior[::STEP, ::STEP] = False
    use &= interior[g["active"]]
    stats.update(
        before_exclusion=len(original), after_exclusion=len(h), rays=len(use), test=int(use.sum())
    )
    cr = {k: g[k][use] for k in ("p", "d", "t")}
    cr["depth"] = depth[use]
    return cr, stats


def metrics(cr, q):
    if not len(cr["t"]):
        return dict(available=0, within1=0, within2=0, within4=0, median=None)
    pred = crossings(cr["p"], cr["d"], cr["t"], q)
    error = abs(pred - cr["depth"])
    finite = np.isfinite(error)
    return dict(
        available=int(finite.sum()),
        within1=int((error <= 1).sum()),
        within2=int((error <= 2).sum()),
        within4=int((error <= 4).sum()),
        median=round(float(np.median(error[finite])), 5) if finite.any() else None,
    )


def evaluate(v, i, f, g, h, excluded=None, *, profiles=None, local_profiles=None, with_local=True):
    regional = (v.number, i) == (139, 50)
    q, selection = seed(f, regional)
    coarse, ridge, base, diag = refine(f, q, v, profiles=profiles)
    methods = baselines(f)
    methods.update(review=q, coarse=coarse, ridge=ridge)
    if with_local:
        local = prune(methods["local"], f["Q"])
        _, matched, _, _ = refine(f, local, v, profiles=local_profiles)
        methods["local_ridge"] = matched
    cr, stats = targets(g, h, excluded)
    main = {k: metrics(cr, a) for k, a in methods.items()}
    secondary = None
    if v.number == 139 and i in CASES:
        ref = v.grid(i)[0]
        secondary = {k: one_way(ref, a) for k, a in methods.items()}
    return dict(
        scroll=v.number,
        middle=i,
        regional=regional,
        geometry=describe_mesh(ridge, base, v),
        selection=selection,
        profile=diag,
        reference=stats,
        atlas=main,
        numbered=secondary,
        digests={k: sha(a) for k, a in methods.items()},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scroll", type=int, choices=(139, 1447))
    parser.add_argument("out", type=Path)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument(
        "--middle", type=int, nargs="+", help="Subset of registered tests, or development cases"
    )
    parser.add_argument("--ct", type=Path, help="Complete native CT Zarr root")
    inputs(parser)
    args = parser.parse_args()
    choice = args.middle or (CASES if args.scroll == 139 else list(DEVELOPMENT[1447]))
    allowed = set(DEVELOPMENT[args.scroll])
    if args.scroll == 139:
        allowed.update(CASES)
    if set(choice) - allowed or len(set(choice)) != len(choice):
        parser.error("Choose unique middle indices from the registered list")
    if args.out.exists():
        parser.error("Use a new report directory")
    args.out.mkdir(parents=True)
    v = Scan(
        args.scroll,
        args.fetch or args.offline,
        online=args.fetch is not None,
        ct=args.ct,
        m7=args.m7,
    )

    def source():
        return patches(args.atlas, v, v.online)

    excluded = exclude(v, source) if v.number == 139 and set(choice).intersection(CASES) else []
    (args.out / "excluded.json").write_text(json.dumps(excluded) + "\n", encoding="utf-8")
    for i in choice:
        f = measure(v, i - 1, i + 1, 1)[0]
        g = dense_rays(f)
        h, total = collect(g, source(), v.keys["raw"])
        develop = i in DEVELOPMENT[v.number]
        result = evaluate(v, i, f, g, h, None if develop else excluded)
        result["patch_count"] = total
        (args.out / f"{v.number}-{i}.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(
            v.number,
            i,
            result["reference"]["test"],
            result["atlas"]["ridge"]["within2"],
            flush=True,
        )


if __name__ == "__main__":
    main()
