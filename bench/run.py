"""Replay the native CT experiment with prediction and scoring in separate steps.

    python -m bench.run predict --cache /data/ct --run output/main --jobs 2 --fetch
    python -m bench.run score --cache /data/ct --run output/main --fetch

Use --fetch only when you want to permit network access. The default experiment
uses the 439 public starts from CanadaApollo6. Use a separate --run directory
for each split. A full scoring run requires all predictions for that split.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
import platform
import time

import numpy as np
import scipy

from scroll_layers.trace import DEFAULT_LIMIT, Trace, trace
from scroll_layers.volume import PublicScan
from . import sources


ALGORITHM = ("_front.py", "_offset.py", "_geometry.py", "_agreement.py",
             "trace.py", "volume.py", "kernels.cpp")
PROTOCOL = ("development.py", "aggregate.py", "sources.py", "metric.py", "run.py")


def _bytes(value):
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def digest(value):
    return hashlib.sha256(_bytes(value)).hexdigest()


def sources_sha():
    """Hash the numerical sources and experiment separately from the native binary."""
    root = Path(__file__).resolve().parents[1]
    result = {}
    for package, files in [("scroll_layers", ALGORITHM), ("bench", PROTOCOL)]:
        for name in files:
            path = root / package / name
            result[f"{package}/{name}"] = hashlib.sha256(path.read_bytes()).hexdigest()
    return result


def selection(cache, split, fetch=False):
    if split == "evaluation":
        return sources.protocol(cache, fetch=fetch)[0]["starts"]
    from .development import development, external
    select = {"development": development, "external": external}[split]
    return select(cache, fetch=fetch)


def _identity(prompt, source):
    return digest({"prompt": prompt, "source": source, "limit": DEFAULT_LIMIT})


def _array_hash(xyz, valid, score):
    h = hashlib.sha256()
    for a, code in ((xyz, "<f8"), (valid, "u1"), (score, "<f8")):
        h.update(np.ascontiguousarray(a, dtype=code))
    return h.hexdigest()


def _write_json(path, value):
    with sources._output(path) as output:
        output.write(_bytes(value)+b"\n")


def read_prediction(path, identity):
    with np.load(path, allow_pickle=False) as data:
        if str(data["identity"]) != identity:
            raise ValueError(f"{path} belongs to a different prompt, limit or version")
        xyz, keep, score = (data[k] for k in ("xyz", "valid", "disagreement"))
        if (xyz.shape != (13, 37, 3) or keep.shape != (13, 37) or score.shape != keep.shape
                or keep.dtype != np.bool_ or not keep[0].all() or not (xyz[~keep] == -1.).all()
                or not np.isfinite(xyz).all() or not np.isfinite(score).all()
                or (xyz[keep] < 0.).any() or float(data["limit"]) != DEFAULT_LIMIT
                or str(data["geometry"]) != _array_hash(xyz, keep, score)):
            raise ValueError(f"Damaged prediction at {path}")
        info = {k: data[k].item() for k in ("identity", "geometry", "ct", "blocks",
                                            "load_seconds", "solve_seconds", "cpu_seconds")}
    return Trace(xyz, keep, score, DEFAULT_LIMIT), info


def _predict(task):
    """No ATLAS grid, row ID, reference location or target is passed to the tracer."""
    prompt, identity, path, cache, fetch, workers = task
    p, v = prompt["seed"], prompt["advance"]
    if path.exists():
        t, info = read_prediction(path, identity)
        if not np.array_equal(t.xyz[0, ::6], p):
            raise ValueError(f"Seed mismatch at {path}")
        return info
    start = time.perf_counter()
    win = PublicScan(prompt["volume_url"], cache, fetch=fetch, workers=workers).window(p, v)
    ready = time.perf_counter()
    cpu = time.process_time()
    t = trace(win.image, p, v, origin=win.origin)
    sec, elapsed = time.perf_counter()-ready, time.process_time()-cpu
    info = dict(identity=identity, ct=win.sha256, blocks=len(win.blocks),
                geometry=_array_hash(t.xyz, t.valid, t.disagreement),
                load_seconds=ready-start, solve_seconds=sec, cpu_seconds=elapsed)
    with sources._output(path) as out:
        np.savez(out, xyz=t.xyz, valid=t.valid, disagreement=t.disagreement,
                 limit=t.limit, **info)
    return info


def _score(task):
    from .metric import Reference
    key, site, cache, path, identity = task
    t, info = read_prediction(path, identity)
    if not np.array_equal(t.xyz[0, ::6], site["seed"]):
        raise ValueError(f"Seed mismatch for {key}")
    grid = sources.reference(cache, key, site)
    return Reference(grid, site).score(t.xyz, t.valid), info


def _map(fn, tasks, jobs):
    if jobs == 1:
        return list(map(fn, tasks))
    with ProcessPoolExecutor(jobs, mp_context=get_context("spawn")) as pool:
        return list(pool.map(fn, tasks))


def _version():
    from scroll_layers import _kernels
    import importlib.util
    kernel = Path(_kernels.__file__)
    tracer = Path(importlib.util.find_spec("scroll_layers.trace").origin).resolve()
    if tracer != Path(__file__).resolve().parents[1]/"scroll_layers"/"trace.py":
        raise RuntimeError("Run from the evaluation checkout using an in-place native build")
    return dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                machine=platform.machine(), compiler=platform.python_compiler(),
                kernel=hashlib.sha256(kernel.read_bytes()).hexdigest())


def experiment(args):
    cache = args.cache
    folder = args.run
    files, env = sources_sha(), _version()
    revision = digest(files)
    starts = selection(cache, args.split, args.fetch)
    prompts = sources.prompts(starts)
    meta = dict(split=args.split, sites=len(prompts), prompts=digest(prompts),
                limit=DEFAULT_LIMIT, files=files, revision=revision, environment=env)
    config = folder/"experiment.json"
    if config.exists():
        if json.loads(config.read_bytes()) != meta:
            raise ValueError("This output uses different inputs, code, environment or split")
    elif args.command == "predict":
        _write_json(config, meta)
    else:
        raise FileNotFoundError("Run prediction before scoring")

    keys = sorted(prompts)
    if args.only:
        if args.only not in starts:
            raise ValueError("Unknown prompt")
        keys = [args.only]
    if args.command == "predict":
        keys = keys[args.start:args.stop]
    if not keys:
        raise ValueError("Empty selection")

    def location(k):
        return folder/"predictions"/(k+".npz")

    ids = {k: _identity(prompts[k], revision) for k in keys}
    before = time.perf_counter()
    if args.command == "predict":
        inputs = [(prompts[k], ids[k], location(k), cache, args.fetch, args.workers) for k in keys]
        rows = _map(_predict, inputs, args.jobs)
    else:
        missing = [k for k in keys if not location(k).is_file()]
        if missing:
            raise ValueError(f"Missing {len(missing)} predictions, first {missing[0]}")
        targets = {k: starts[k] for k in keys}
        sources.prepare(cache, targets, fetch=args.fetch)
        scores, rows = zip(*_map(_score, [
            (k, starts[k], cache, location(k), ids[k]) for k in keys
        ], args.jobs))
        out = folder if not args.only else folder/"single"/args.only
        _write_json(out/"candidate.json", dict(zip(keys, scores)))
        _write_json(out/"measurements.json", dict(zip(keys, rows)))
    times = np.array([[r[k] for k in ("load_seconds", "solve_seconds", "cpu_seconds")]
                      for r in rows])
    print(f"{args.command} {len(keys)} sites in {time.perf_counter()-before:.2f} s")
    print("load, solve and CPU seconds (p10, p50, p90)")
    print(np.round(np.percentile(times, [10, 50, 90], axis=0), 3))
    print("numerical revision", revision)
    print("prompt set", meta["prompts"])


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("command", choices=["predict", "score"])
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--run", required=True, type=Path)
    cli.add_argument("--split", choices=["evaluation", "development", "external"], default="evaluation")
    cli.add_argument("--jobs", type=int, default=1, help="CPU processes")
    cli.add_argument("--workers", type=int, default=3, help="download threads per process")
    cli.add_argument("--fetch", action="store_true", help="permit public downloads")
    cli.add_argument("--only", metavar="ID", help="single-site replay, never included as a full table")
    cli.add_argument("--start", type=int, default=0, help="prediction batch start index, sorted IDs")
    cli.add_argument("--stop", type=int, help="exclusive end index for a prediction batch")
    args = cli.parse_args(argv)
    if args.jobs < 1 or not 1 <= args.workers <= 16 or args.start < 0:
        cli.error("Invalid process count, worker count or index")
    if args.start or args.stop is not None:
        if args.command != "predict" or args.only or (args.stop is not None and args.stop <= args.start):
            cli.error("Batch indices are for prediction only and require a nonempty interval")
    if args.fetch and args.jobs*args.workers > 16:
        cli.error("Limit parallel requests to 16 in total")
    try:
        experiment(args)
    except (OSError, ValueError, RuntimeError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
