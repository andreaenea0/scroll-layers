"""Simulate one yes/no review of the chosen seven-point extension.

Prepare all marker locations with predictions alone. The comparison only
opens reference geometry after checking the complete saved request set.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from scroll_layers.proposals import select
from scroll_layers.spot import locations, pick, trim
from . import aggregate, entry, extra, metric, run, sources
from .overlap_trial import ROOT, encode

FILES = ("scroll_layers/spot.py", "scroll_layers/proposals.py", "bench/spot_trial.py",
         "bench/entry.py", "bench/metric.py", "bench/aggregate.py", "bench/sources.py")
RANDOM = tuple("uniform"+str(i) for i in range(5))
POLICIES = ("priority", "center", "distal", *RANDOM)
METHODS = ("before", *POLICIES, "sensitive", "tolerant")


def version():
    return {f: sha256((ROOT/f).read_bytes()).hexdigest() for f in FILES}


def read(key, site, backend, fiber):
    prompt = sources.prompts({key: site})[key]
    with np.load(backend/"records"/key/"grid.npz", allow_pickle=False) as g:
        if str(g["prompt_sha256"]) != extra.digest(prompt):
            raise ValueError("Check common prompt")
        a = g["accepted_xyz"], g["accepted_ok"]
    with np.load(fiber/"predictions"/(key+".npz"), allow_pickle=False) as g:
        b = g["xyz"], g["valid"]
        if run._array_hash(*b, g["risk"]) != str(g["geometry"]):
            raise ValueError("Damaged fiber result")
    for p, mask in (a, b):
        if not np.allclose(p[0, ::6], prompt["seed"], rtol=0., atol=.01):
            raise ValueError("Different rim")
    choice, counts = select(a, b)
    return (a, b)[choice], (a, b)[1-choice], choice, counts


def digest(pair):
    p, mask = pair
    q = np.where(mask[..., None], p, -1.).astype("<f8")
    return sha256(q.tobytes()+mask.tobytes()).hexdigest()


def request(key, first, other, choice, counts):
    sites = locations(first, other)
    r, c, xyz, _, distance, separation = sites
    record = dict(selected=digest(first), alternative=digest(other), index=choice,
                  counts=list(counts), sites={})
    if not len(r):
        return record
    if len(r) != counts[choice]:
        raise ArithmeticError("Unexpected central face set")
    center = (r-6.5)**2+.25*(c-17.5)**2
    distal = (r-9.)**2+.25*(c-17.5)**2
    seed = int.from_bytes(sha256(key.encode()).digest()[:8], "little")
    uniform = np.random.default_rng(seed).integers(len(r), size=len(RANDOM))
    options = (pick(sites), center.argmin(), distal.argmin(), *uniform)
    for name, i in zip(POLICIES, options):
        marker = dict(rc=[int(r[i]), int(c[i])], xyz=xyz[i].tolist())
        if np.isfinite(distance[i]):
            marker.update(gap=float(distance[i]), normal=float(separation[i]))
        record["sites"][name] = marker
    return record


def prepare(cache, backend, fiber, out, subset):
    sites = entry.inputs(cache, subset)
    requests = {k: request(k, *read(k, sites[k], backend, fiber)) for k in sorted(sites)}
    header = dict(sources=version(), subset=subset, requests=requests)
    out.mkdir(parents=True)
    (out/"requests.json").write_bytes(encode(header))
    return requests


def trial(cache, key, site, pairs, request_data):
    proposal, other, choice, counts = pairs
    if request(key, *pairs) != request_data:
        raise ValueError("Prediction or marker changed")
    target = metric.Reference(sources.reference(cache, key, site), site)
    baseline, diag = target.score(*proposal, diagnostics=True)
    if baseline["predicted"] != counts[choice]:
        raise ValueError("Unexpected reverse count")
    ids = diag["face_rc"]
    ds = diag["reverse_distance"]
    indices = {tuple(rc): i for i, rc in enumerate(ids)}
    bad = np.zeros((12, 36), dtype=bool)
    if len(ids):
        bad[tuple(ids[ds >= 8.].T)] = True
    baseline["largest_distant"] = int(np.bincount(ndi.label(bad)[0].ravel())[1:].max(initial=0))
    data = {"before": baseline}
    cuts, denied = {}, {}
    points = request_data["sites"]
    for method in METHODS[1:]:
        policy = method if method in POLICIES else "priority"
        threshold = {"sensitive": 4., "tolerant": 8.}.get(method, 6.)
        data[method] = baseline
        denied[method] = False
        if not points:
            continue
        rc = tuple(points[policy]["rc"])
        if ds[indices[rc]] < threshold:
            continue
        denied[method] = True
        if rc not in cuts:
            cuts[rc] = entry._distance(target, *trim(proposal, *rc))
        data[method] = cuts[rc]
    mark = None
    if points:
        chosen = points["priority"]
        distance = float(ds[indices[tuple(chosen["rc"])]])
        mark = dict(rc=chosen["rc"], gap=chosen.get("gap"),
                    distance=distance if np.isfinite(distance) else None)
    return dict(scores=data, denied=denied, priority=mark)


def summarize(sites, rows):
    groups = sorted({s["scroll"] for s in sites.values()})
    scrolls, blocks = {}, []
    for group in groups:
        keys = sorted(k for k in sites if sites[k]["scroll"] == group)
        block = np.array([sites[k]["seed"][3] for k in keys])//1024
        ids = np.unique(block, axis=0, return_inverse=True)[1].ravel()
        coverage = np.array([[rows[k]["scores"][m]["coverage"] for m in METHODS] for k in keys])
        blocks.append((coverage, ids))
        table = {}
        for m in METHODS:
            z = [rows[k]["scores"][m] for k in keys]
            table[m] = aggregate._summary(z)
        scrolls[group] = table
    overall = {}
    for m in METHODS:
        z = [r["scores"][m] for r in rows.values()]
        total = aggregate._pooled(aggregate._combine([t[m] for t in scrolls.values()],
                                                     aggregate._COUNTS))
        active = [v[m]["reverse"] for v in scrolls.values() if v[m]["reverse"] is not None]
        overall[m] = dict(**total, reverse_active_scrolls=aggregate._average(active),
                          active_scrolls=len(active), denied=sum(r["denied"].get(m, False)
                                                                for r in rows.values()),
                          any_distant=sum(v["off"] > 0 for v in z),
                          nine_connected=sum(v["largest_distant"] >= 9 for v in z),
                          largest=max(v["largest_distant"] for v in z))
    spatial = aggregate._resampled_means(blocks, 10000, True)
    shifts = {}
    for m in ("priority", "center", "distal", "sensitive", "tolerant"):
        diff = spatial[:, METHODS.index(m)]-spatial[:, 0]
        shifts[m] = np.percentile(diff, [2.5, 97.5]).tolist()
    uniform = {}
    for k in ("coverage", "reverse_active_scrolls", "matched", "distant", "denied", "usable"):
        uniform[k] = float(np.mean([overall[m][k] for m in RANDOM]))

    # Missed failures even when the candidate and the other trace agree.
    concordant = [r for r in rows.values() if r["priority"] is not None and
                  r["priority"]["gap"] is not None and r["priority"]["gap"] <= 4.]
    checks = dict(near=len(concordant),
                  near_distant=sum(r["scores"]["before"]["off"] > 0 for r in concordant),
                  near_rejected=sum(r["denied"]["priority"] for r in concordant))
    return dict(overall=overall, uniform_mean=uniform, spatial_delta=shifts,
                agreement=checks, by_scroll=scrolls)


def score(cache, backend, fiber, out, subset):
    sites = entry.inputs(cache, subset)
    payload = (out/"requests.json").read_bytes()
    doc = json.loads(payload)
    requests = doc["requests"]
    if doc["subset"] != subset or doc["sources"] != version() or set(requests) != set(sites):
        raise ValueError("Check study version")
    records = {}
    for key in sorted(sites):
        pair = read(key, sites[key], backend, fiber)
        records[key] = trial(cache, key, sites[key], pair, requests[key])
    table = summarize(sites, records)
    for name in ("before", "priority", "center", "distal", "sensitive", "tolerant"):
        row = table["overall"][name]
        print(name, row["denied"], round(row["coverage"], 5), round(row["reverse_active_scrolls"], 5),
              row["matched"], row["predicted"], row["distant"], row["nine_connected"])
    result = dict(subset=subset, sources=version(), request_sha256=sha256(payload).hexdigest(),
                  results=table, records={})
    for key, r in records.items():
        score_row = r["scores"]
        result["records"][key] = dict(marker=r["priority"], rejected=r["denied"]["priority"],
                                      before=[score_row["before"][k] for k in
                                              ("coverage", "reverse", "predicted", "off")])
        if r["denied"]["priority"]:
            result["records"][key]["after"] = [score_row["priority"][k] for k in
                                               ("coverage", "reverse", "predicted", "off")]
    with (out/"results.json").open("xb") as file:
        file.write(encode(result))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("prepare", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--backend", type=Path, required=True)
    parser.add_argument("--fiber", type=Path, required=True)
    parser.add_argument("--subset", choices=("evaluation", "external", "reserve"), required=True)
    args = parser.parse_args()
    call = prepare if args.phase == "prepare" else score
    call(args.cache, args.backend, args.fiber, args.out, args.subset)


if __name__ == "__main__":
    main()
