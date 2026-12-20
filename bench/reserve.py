"""Resume the two fixed CPU proposals on the separated ATLAS sites."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from . import extra, fiber, run, sources


SITES = "4efd3c7c5df2ab405465f88e4f66b492d7f403fef907baa7bca6e0d4f340e3f5"
PROMPTS = "fb8f8caffedc63d04b322710300d0ef1866f0f5cafc22c292db0536a019af724"


def load(cache):
    sites = json.loads((cache/"reserve.json").read_bytes())
    if (len(sites) != 174 or extra.digest(sites) != SITES or
            extra.digest(sources.prompts(sites)) != PROMPTS):
        raise ValueError("Recreate the separated sites with bench.reserve_sites")
    return sites


def order(sites):
    groups = defaultdict(list)
    for k in sorted(sites):
        groups[sources._scroll(k)].append(k)
    return [v[i] for i in range(max(map(len, groups.values()))) for v in groups.values() if i < len(v)]


def predict(cache, out, *, fetch=False, workers=4, seconds=None, first=0, step=1):
    """First and step partition the fixed order into independent, resumable lanes."""
    start = time.monotonic()
    sites = load(cache)
    prompts = sources.prompts(sites)
    version = run.digest(run.sources_sha())
    revision = dict(core=version, fiber=fiber._fingerprint(), prompts=PROMPTS,
                    runner=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    record = out/"sources.json"
    if record.exists():
        if json.loads(record.read_bytes()) != revision:
            raise ValueError("Prediction environment changed")
    else:
        run._write_json(record, revision)

    base = out/"default"
    checked = out/"fiber"
    for key in order(sites)[first::step]:
        if seconds and time.monotonic()-start >= seconds:
            break
        prompt = prompts[key]
        path = base/"predictions"/(key+".npz")
        guarded = checked/"predictions"/(key+".npz")
        identity = run._identity(prompt, version)
        info = run._predict((prompt, identity, path, cache, fetch, workers))
        if not guarded.exists():
            fiber._case((cache, base, key, prompt, version, checked))
            print(key, "predicted", flush=True)
        with np.load(guarded, allow_pickle=False) as g:
            if (str(g["ct"]) != info["ct"] or str(g["identity"]) != identity
                    or str(g["geometry"]) != run._array_hash(g["xyz"], g["valid"], g["risk"])):
                raise ValueError("Incompatible fiber result")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--seconds", type=int)
    parser.add_argument("--first", type=int, default=0)
    parser.add_argument("--step", type=int, default=1)
    args = parser.parse_args()
    if not 0 <= args.first < args.step or (args.seconds is not None and args.seconds <= 0):
        parser.error("Use a zero-based lane index and a positive time budget")
    predict(args.cache, args.out, fetch=args.fetch, workers=args.workers, seconds=args.seconds,
            first=args.first, step=args.step)


if __name__ == "__main__":
    main()
