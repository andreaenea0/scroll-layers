"""Simulated follow-up inspections on frozen 49-landmark CT proposals.

The selector is deliberately separate from the reference oracle. Answering
a request requires a reference. Fitting the answer and rechecking the CT
does not. No correction can be applied outside an accepted vertex.
"""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
import numpy as np

from bench.metric import _nearest
from bench.span_predict import sha
from scroll_layers.adjust import LIMIT, suggestions, revise
from scroll_layers.scan import NativeScan
from .fourth import HASH, SCANS, selection, pinned
from .quality import Target
from .regions import ROOT, encode
from .screens import load, retrieve, revision, _digest


POLICIES = ("mixed", "uniform", "risk", "random0", "random1", "random2")
BUDGET = (4, 8, 16)


def sources():
    files = ("scroll_layers/adjust.py", "regions/edits.py", "bench/metric.py")
    return {**revision(), **{f: sha(ROOT.parent/f) for f in files}}


def start(root, case, doc):
    data, pin, info = load(root/"lattice"/case, doc, "lattice")
    masks, rec = retrieve(root/"screen/lattice"/(case+".npz"), info)
    return data, pin, masks["compact"], rec["results"]["compact"]


def requests(case, data, pin, valid):
    output = {}
    for method in POLICIES:
        if method.startswith("random"):
            choices = np.argwhere(valid & ~pin)
            seed = hashlib.sha256(f"inspection-v1/{method}/{case}".encode()).digest()[:8]
            rng = np.random.default_rng(int.from_bytes(seed, "big"))
            sites = choices[rng.permutation(len(choices))[:max(BUDGET)]]
        else:
            sites = suggestions(valid, data["risk"], pin, max(BUDGET), policy=method)
        output[method] = sites.tolist()
    return output


def nearest(truth, trial, sites):
    """Optimistic nearest-surface response over up to 36 adjacent reference faces."""
    if not len(sites):
        return np.empty((0, 3))
    q = trial[tuple(sites.T)]
    cells = sites[:, None, :]+np.array(list(np.ndindex(6, 6)))[None, :, :]-3
    cells = np.clip(cells, 0, np.array(truth.shape[:2])-2).reshape(-1, 2)
    i, j = cells.T
    quads = np.stack((truth[i, j], truth[i, j+1], truth[i+1, j], truth[i+1, j+1]), axis=1)
    cost, u, v = _nearest(np.repeat(q, 36, axis=0), quads)
    selected = 36*np.arange(len(q))+cost.reshape(-1, 36).argmin(axis=1)
    u, v = u[selected, None], v[selected, None]
    a, b, c, d = quads[selected].transpose(1, 0, 2)
    return ((1.-v)*((1.-u)*a+u*b)+v*((1.-u)*c+u*d)).astype("<f4").astype(float)


def answer(case, grid, queries, truth):
    out = {}
    for key, chosen in queries.items():
        sites = np.asarray(chosen, dtype=int).reshape(-1, 2)
        points = nearest(truth, grid, sites)
        distances = np.linalg.norm(points-grid[tuple(sites.T)], axis=1)
        use = (distances > 2.) & (distances <= LIMIT)
        out[key] = dict(sites=chosen, values=[p.tolist() if flag else None for p, flag in zip(points, use)],
                        beyond=(distances > LIMIT).tolist())
    return dict(case=case, grid=_digest(grid), answers=out)


def decision(entry, n):
    sites = np.array(entry["sites"][:n], dtype=int).reshape(-1, 2)
    values = entry["values"][:n]
    if len(sites) != len(values) or len(entry["beyond"][:n]) != len(values):
        raise ValueError("Malformed answer")
    take = np.array([q is not None for q in values], dtype=bool)
    new = np.asarray([q for q in values if q is not None], dtype=float).reshape(-1, 3)
    return sites[take], new, dict(requests=len(values), large=sum(entry["beyond"][:n]), edits=len(new))


def corrected(data, pin, valid, scan, entry, n):
    sites, values, detail = decision(entry, n)
    work = data["unmasked"].astype(float)
    start_cpu = time.process_time()
    start_wall = time.perf_counter()
    if not len(sites):
        grid, mask, evidence = work, valid, []
    else:
        grid, mask, _, evidence = revise(scan, work, data["spline"].astype(float),
                                         valid, pin, sites, values, limit=2)
    detail.update(cpu_seconds=time.process_time()-start_cpu, elapsed_seconds=time.perf_counter()-start_wall,
                  retained=int(mask[tuple(sites.T)].sum()), ct_sha256=[w["ct_sha256"] for w in evidence])
    return grid.astype("<f4"), mask, detail


def _write_once(file, value):
    if file.exists():
        if file.read_bytes() != value:
            raise ValueError(f"{file.name} differs from the computed document")
        return
    file.parent.mkdir(parents=True, exist_ok=True)
    with file.open("xb") as f:
        f.write(value)


def predicted(path, inputs, pin, valid, original):
    with np.load(path, allow_pickle=False) as doc:
        grid, mask = doc["xyz"], doc["valid"]
        record = json.loads(str(doc["info"]))
    if (record["input"] != inputs or record["xyz"] != _digest(grid) or record["valid"] != _digest(mask)
            or not np.array_equal(grid[pin], original[pin]) or (mask & ~valid).any()):
        raise ValueError("Changed inputs or outputs")
    return grid, mask, record["detail"]


def operate(args, case, doc, truth):
    data, pin, valid, mask_sha = start(args.out, case, doc)
    folder = args.out/"edits"/case
    questions = folder/"requests.json"
    answers = folder/"answers.json"
    asks = requests(case, data, pin, valid)
    if args.phase == "request":
        _write_once(questions, encode(asks))
        return
    if questions.read_bytes() != encode(asks):
        raise ValueError("Unexpected list of inspection requests")
    p = data["unmasked"]
    if args.phase in ("answer", "score"):
        response = answer(case, p, asks, truth)
        if args.phase == "answer":
            _write_once(answers, encode(response))
            return
        if answers.read_bytes() != encode(response):
            raise ValueError("Oracle answer mismatch")
    responses = json.loads(answers.read_bytes())
    if (responses["grid"] != _digest(p) or responses["case"] != case or
            {k: v["sites"] for k, v in responses["answers"].items()} != asks):
        raise ValueError("Mismatched questions, geometry or case")
    if args.phase == "predict":
        scan = NativeScan(doc["volume_url"], args.cache, fetch=args.fetch)
    else:
        metric = Target(truth, doc["rows"], SCANS[case.split("-")[0]][1])
        reference, before = metric.coverage(p, valid)
        results = {}
    digests = dict(sources=sources(), answers=sha(answers), mask=mask_sha,
                   prior=_digest(data["spline"]), volume=doc["volume_url"])
    for policy in args.policies or POLICIES:
        record = responses["answers"][policy]
        for n in BUDGET:
            key = f"{policy}-{n}"
            inputs = dict(**digests, key=key)
            file = folder/(key+".npz")
            if args.phase == "predict" and not file.exists():
                grid, keep, detail = corrected(data, pin, valid, scan, record, n)
                meta = dict(input=inputs, xyz=_digest(grid), valid=_digest(keep), detail=detail)
                with NamedTemporaryFile(dir=folder, delete=False) as tmp:
                    np.savez(tmp, xyz=grid, valid=keep, info=json.dumps(meta, allow_nan=False))
                    path = Path(tmp.name)
                path.rename(file)
            xyz, ok, notes = predicted(file, inputs, pin, valid, p)
            if args.phase == "score":
                sites, new, detail = decision(record, n)
                if (any(notes[k] != v for k, v in detail.items())
                        or not np.array_equal(xyz[tuple(sites.T)], new)
                        or notes["retained"] != int(ok[tuple(sites.T)].sum())):
                    raise ValueError("Edits or acceptance totals changed")
                stats, _ = metric.coverage(xyz, ok, before)
                if stats["irregular"] or stats["hits"] != reference["hits"]+stats["gained"]-stats["lost"]:
                    raise ValueError("Irregular surface or inconsistent count")
                results[key] = dict(**notes, **stats, xyz_sha256=_digest(xyz), mask_sha256=_digest(ok))
    if args.phase == "score":
        return dict(start=reference, results=results, answers_sha256=digests["answers"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("request", "answer", "predict", "score"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path("cache"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--cases", nargs="+")
    parser.add_argument("--policies", choices=POLICIES, nargs="+")
    args = parser.parse_args()
    if args.policies and args.phase != "predict":
        parser.error("--policies applies only to prediction")
    if args.cases and args.phase == "score":
        parser.error("Count every region when scoring")
    docs = pinned(args.out/"sparse.json", "sparse")
    targets = {}
    if args.phase in ("answer", "score"):
        targets, _, _ = selection(args.out/"mesh", args.fetch)
    cases = {}
    for case in args.cases or sorted(docs):
        cases[case] = operate(args, case, docs[case], targets.get(case))
        print(case, args.phase, flush=True)
    if args.phase == "score":
        summary = dict(inputs=HASH, sources=sources(), cases=cases)
        _write_once(args.out/"edits/scores.json", encode(summary))


if __name__ == "__main__":
    main()
