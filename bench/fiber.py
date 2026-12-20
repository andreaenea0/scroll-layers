"""Re-score the optional fiber mask on a saved, complete experiment.

First run bench.run predict and bench.run score on the chosen split.
This command works offline using the same CT, prompts and references.
"""

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from . import run, sources
from .metric import Reference
from scroll_layers.fiber import filter_fibers
from scroll_layers.volume import PublicScan


def _fingerprint():
    root = Path(__file__).resolve().parents[1]
    return {f: hashlib.sha256((root/f).read_bytes()).hexdigest()
            for f in ("scroll_layers/fiber.py", "bench/fiber.py")}


def _case(args):
    cache, folder, key, prompt, version, out = args
    identity = run._identity(prompt, version)
    original, info = run.read_prediction(folder/"predictions"/(key+".npz"), identity)
    source = PublicScan(prompt["volume_url"], cache)
    volume = source.window(prompt["seed"], prompt["advance"])
    if info["ct"] != volume.sha256:
        raise ValueError(f"{key} has a different CT window")
    before = time.process_time()
    result = filter_fibers(volume.image, original, origin=volume.origin)
    used = time.process_time()-before
    if np.any(result.faces & ~original.faces):
        raise ValueError("The mask added a new face")
    digest = run._array_hash(result.xyz, result.valid, result.disagreement)
    with sources._output(out/"predictions"/(key+".npz")) as f:
        np.savez(f, xyz=result.xyz, valid=result.valid, risk=result.disagreement,
                 geometry=digest, identity=identity, ct=volume.sha256)
    return dict(ct=volume.sha256, geometry=digest, cpu_seconds=used)


def _score(args):
    cache, out, key, site, expected = args
    with np.load(out/"predictions"/(key+".npz"), allow_pickle=False) as data:
        xyz, valid, risk = data["xyz"], data["valid"], data["risk"]
        if run._array_hash(xyz, valid, risk) != expected:
            raise ValueError(f"Geometry mismatch for {key}")
    return Reference(sources.reference(cache, key, site), site).score(xyz, valid)


def evaluate(cache, folder, split, out, jobs):
    sites = run.selection(cache, split)
    prompts = sources.prompts(sites)
    meta = json.loads((folder/"experiment.json").read_bytes())
    version = run.digest(run.sources_sha())
    if (meta["revision"] != version or meta["split"] != split
            or meta["prompts"] != run.digest(prompts) or meta["limit"] != run.DEFAULT_LIMIT):
        raise ValueError("The supplied run does not match the code, split and prompts")
    baseline = json.loads((folder/"candidate.json").read_bytes())
    if set(baseline) != set(sites):
        raise ValueError("The original results are incomplete")
    out.mkdir(parents=True, exist_ok=False)
    run._write_json(out/"experiment.json", dict(primary=meta, extension=_fingerprint()))
    keys = sorted(prompts)
    rows = run._map(_case, [(cache, folder, key, prompts[key], version, out)
                            for key in keys], jobs)
    measurements = dict(zip(keys, rows, strict=True))
    run._write_json(out/"measurements.json", measurements)
    scores = run._map(_score, [(cache, out, k, sites[k], measurements[k]["geometry"])
                               for k in keys], jobs)
    data = dict(zip(keys, scores, strict=True))
    run._write_json(out/"candidate.json", data)
    print(split, len(keys), run.digest(data))


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--run", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path, help="new directory")
    cli.add_argument("--split", choices=["evaluation", "development", "external"], default="evaluation")
    cli.add_argument("--jobs", type=int, default=1)
    args = cli.parse_args(argv)
    if args.jobs < 1:
        cli.error("Use a positive number of processes")
    evaluate(args.cache, args.run, args.split, args.out, args.jobs)


if __name__ == "__main__":
    main()
