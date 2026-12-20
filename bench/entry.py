"""Re-score native and fiber-checked grids and apply the optional width veto."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from scroll_layers.proposals import central, entry_width, select
from . import aggregate, extra, metric, reserve, run, sources


def _stopped():
    return dict(coverage=0., within=0., early=0., late=0., missed=1.,
                reverse=0, off=0, predicted=0, quads=0, steps=0, bad=0,
                largest_distant=0)


def _distance(target, xyz, ok):
    row, diagnostic = target.score(xyz, ok, diagnostics=True)
    bad = np.zeros((12, 36), dtype=bool)
    ids = diagnostic["face_rc"][diagnostic["reverse_distance"] >= 8.]
    if len(ids):
        bad[tuple(ids.T)] = True
    if row["off"] != int(bad.sum()) or row["predicted"] != central(xyz, ok):
        raise ValueError("Central face count differs from the independent metric")
    row["largest_distant"] = int(np.bincount(ndi.label(bad)[0].ravel())[1:].max(initial=0))
    return row


def inputs(cache, subset):
    if subset == "evaluation":
        return sources.protocol(cache)[0]["starts"]
    if subset == "external":
        sites = json.loads((cache/"external.json").read_bytes())
        extra.validate(sites)
        return sites
    return reserve.load(cache)


def versions(directory):
    frozen = Path(__file__).resolve().parents[1]/"evidence/reserve-plan.json"
    plan = json.loads(frozen.read_bytes())
    for name, value in plan["source_sha256"].items():
        if hashlib.sha256((frozen.parents[1]/name).read_bytes()).hexdigest() != value:
            raise ValueError(f"{name} differs from the reserve plan")
    first = json.loads((directory/"sources.json").read_bytes())
    if (first["core"] != run.digest(run.sources_sha()) or first["prompts"] != reserve.PROMPTS
            or first["runner"] != plan["source_sha256"]["bench/reserve.py"]
            or any(first["fiber"].get(k) != plan["source_sha256"][k]
                   for k in ("bench/fiber.py", "scroll_layers/fiber.py"))):
        raise ValueError("Changed CT candidate or identifiers")


def _trial(cache, site, key, backend, fiber, primary):
    # The decision uses two stored predictions alone. The target opens later.
    prompt = sources.prompts({key: site})[key]
    path = backend/"records"/key/"grid.npz"
    with np.load(path, allow_pickle=False) as g:
        if str(g["prompt_sha256"]) != extra.digest(prompt):
            raise ValueError(f"Different seven-point prompt at {key}")
        source = str(g["ct"])
        grids = {m: (g[m+"_xyz"], g[m+"_ok"]) for m in ("villa", "accepted", "refit")}
    with np.load(fiber/"predictions"/(key+".npz"), allow_pickle=False) as g:
        p, v, risk = g["xyz"], g["valid"], g["risk"]
        if run._array_hash(p, v, risk) != str(g["geometry"]):
            raise ValueError(f"Damaged fiber result at {key}")
        grids["fiber"] = p, v
        ct = str(g["ct"])
        identity = str(g["identity"])
    if primary:
        info = json.loads((path.parent/"inputs.json").read_bytes())
        if (hashlib.sha256(path.read_bytes()).hexdigest() != info["grid_sha256"]
                or info["prompt_sha256"] != extra.digest(prompt)
                or source != info["ct"]["sha256"]
                or source != extra.digest(info["ct"]["sha256_by_chunk"])
                or info["ct"]["base"] != prompt["volume_url"]+"/0"):
            raise ValueError("Control input mismatch")
        if identity != run._identity(prompt, run.digest(run.sources_sha())):
            raise ValueError("Candidate revision changed")
        raw, data = run.read_prediction(primary/"default/predictions"/(key+".npz"), identity)
        if ct != data["ct"] or (v & ~raw.valid).any() or not np.array_equal(p[v], raw.xyz[v]):
            raise ValueError("Different CT or geometry for the two Scroll Layers proposals")
        grids["default"] = raw.xyz, raw.valid
    for x, valid in grids.values():
        if not np.allclose(x[0, ::6], prompt["seed"], rtol=0., atol=.01):
            raise ValueError(f"Different starter geometry at {key}")
    options = (grids["accepted"], grids["fiber"])
    decisions = {}
    widths = [entry_width(*pair) for pair in options]
    for limit, method in [(0, "longer"), (6, "width")]:
        winner, _ = select(*options, min_width=limit)
        decisions[method] = "stop" if winner is None else ("accepted", "fiber")[winner]
    grid = sources.reference(cache, key, site)
    sources._check_prompt(grid, site)
    target = metric.Reference(grid, site)
    scores = {m: _distance(target, *g) for m, g in grids.items()}
    for m, choice in decisions.items():
        scores[m] = _stopped() if choice == "stop" else scores[choice]
    return dict(widths=widths, decisions=decisions, scores=scores)


def summary(sites, rows):
    if sites.keys() != rows.keys() or not sites:
        raise ValueError("Require one record per selected start")
    names = list(next(iter(rows.values()))["scores"])
    data, groups = [], {}
    for s in sorted({v["scroll"] for v in sites.values()}):
        keys = sorted(k for k in sites if sites[k]["scroll"] == s)
        groups[s] = {m: [rows[k]["scores"][m] for k in keys] for m in names}
        points = np.array([sites[k]["seed"][3] for k in keys])
        b = np.unique(points//1024, axis=0, return_inverse=True)[1].ravel()
        cov = np.array([[rows[k]["scores"][m]["coverage"] for m in names] for k in keys])
        data.append((cov, b))
    columns = {s: {m: aggregate._summary(g[m]) for m in names} for s, g in groups.items()}
    overall = {}
    for m in names:
        values = [rows[k]["scores"][m] for k in rows]
        for k, item in zip(rows, values):
            aggregate._validate(item, f"{k}/{m}")
        result = aggregate._pooled(aggregate._combine([g[m] for g in columns.values()], aggregate._COUNTS))
        active = [g[m]["reverse"] for g in columns.values() if g[m]["reverse"] is not None]
        overall[m] = dict(**result, active_scrolls=len(active),
                          reverse_active_scrolls=aggregate._average(active),
                          any_distant=sum(v["off"] > 0 for v in values),
                          nine_distant=sum(v["off"] >= 9 for v in values),
                          nine_connected=sum(v["largest_distant"] >= 9 for v in values),
                          largest=max(v["largest_distant"] for v in values))
    means = np.array([x.mean(axis=0) for x, _ in data])
    draws = 10000
    rng = np.random.default_rng(174655)
    reps = {"spatial": aggregate._resampled_means(data, draws, True),
            "scroll": means[rng.integers(len(means), size=(draws, len(means)))].mean(axis=1)}
    comparisons = {}
    for a, b in (("longer", "accepted"), ("width", "longer"), ("width", "accepted")):
        changes = aggregate._intervals(means, reps, names.index(a), names.index(b))
        paired = [aggregate._shared(g, b, a) for g in groups.values()]
        keep = [r for r in paired if r["n"]]
        changes["shared"] = dict(scrolls=len(keep), n=sum(v["n"] for v in keep),
                                 first=aggregate._average([v[b] for v in keep]),
                                 second=aggregate._average([v["candidate"] for v in keep]))
        comparisons[a+"_minus_"+b] = changes
    return dict(overall=overall, scrolls=columns, pairs=comparisons, draws=draws)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subset", required=True, choices=["evaluation", "external", "reserve"])
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--fiber", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sites = inputs(args.cache, args.subset)
    unseen = args.subset == "reserve"
    primary = args.fiber.parent if unseen else None
    if unseen:
        versions(primary)
        from .reserve_sites import confirm
        confirm(args.cache, sites)
    if args.out.exists():
        parser.error("Choose a fresh output directory")
    records = {k: _trial(args.cache, sites[k], k, args.native, args.fiber, primary)
               for k in sorted(sites)}
    full = summary(sites, records)
    report = dict(subset=args.subset, sites=extra.digest(sites), full=full)
    if unseen:
        keep = {s for s, g in full["scrolls"].items() if g["accepted"]["starts"] >= 8}
        restricted = {k: v for k, v in sites.items() if v["scroll"] in keep}
        report["eight_or_more"] = summary(restricted, {k: records[k] for k in restricted})
    args.out.mkdir(exist_ok=False, parents=True)
    run._write_json(args.out/"records.json", records)
    run._write_json(args.out/"summary.json", report)
    print(json.dumps(full["pairs"], indent=2))


if __name__ == "__main__":
    main()
