"""Evaluate the nested accepted masks of a completed single-step experiment.

The depth offsets are independent of limit. Lowering it can only remove
vertices. We replay the connected components on the surviving faces before
rescoring the exact geometry. This is equivalent to calling trace with a
lower limit, without recomputing the eight paths from CT.
"""

import argparse
from pathlib import Path
import json

import numpy as np
from scipy import ndimage as ndi

from scroll_layers._geometry import quadrilaterals
from scroll_layers.trace import Trace, DEFAULT_LIMIT
from . import sources, run
from .metric import Reference


def tighten(trace, limit):
    if not np.isfinite(limit) or not 0 <= limit <= trace.limit:
        raise ValueError("A new limit can only tighten an existing mask")
    eligible = trace.valid & (trace.disagreement <= limit)
    eligible[0] = trace.valid[0]
    components, n = ndi.label(quadrilaterals(eligible))
    use = np.zeros(n+1, dtype=bool)
    use[components[0]] = True
    use[0] = False
    connected = use[components]
    valid = np.zeros_like(eligible)
    for row in (0, 1):
        for col in (0, 1):
            valid[row:row+len(connected), col:col+connected.shape[1]] |= connected
    valid[0] = trace.valid[0]
    return Trace(np.where(valid[:, :, None], trace.xyz, -1.),
                 valid, trace.disagreement.copy(), float(limit))


def evaluate(cache, folder, split, limits):
    sites = run.selection(cache, split)
    prompts = sources.prompts(sites)
    meta = json.loads((folder/"experiment.json").read_bytes())
    version = run.digest(run.sources_sha())
    if (meta["revision"] != version or meta["split"] != split
            or meta["prompts"] != run.digest(prompts) or meta["limit"] != DEFAULT_LIMIT):
        raise ValueError("Source, thresholds or prompts differ from the original run")
    base = json.loads((folder/"candidate.json").read_bytes())
    if set(base) != set(sites):
        raise ValueError("Missing or extra results")
    scores = {limit: {} for limit in limits}
    for key, site in sorted(sites.items()):
        identity = run._identity(prompts[key], version)
        t, _ = run.read_prediction(folder/"predictions"/(key+".npz"), identity)
        ref = Reference(sources.reference(cache, key, site), site)
        if not np.array_equal(tighten(t, DEFAULT_LIMIT).valid, t.valid):
            raise ValueError("Original mask is not connected")
        for limit in limits:
            limited = tighten(t, limit)
            if np.array_equal(t.valid, limited.valid):
                row = base[key]
            else:
                row = ref.score(limited.xyz, limited.valid)
            scores[limit][key] = row
    for limit, results in scores.items():
        dest = folder/f"limit-{limit:g}.json"
        run._write_json(dest, results)
        print(dest, len(results), run.digest(results))


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--run", required=True, type=Path)
    cli.add_argument("--split", choices=["evaluation", "development", "external"], default="evaluation")
    cli.add_argument("--limits", nargs="+", type=float, default=[12., 14.])
    args = cli.parse_args(argv)
    if not all(0 <= limit <= DEFAULT_LIMIT for limit in args.limits):
        cli.error("Limits must be between zero and the original threshold")
    evaluate(args.cache, args.run, args.split, args.limits)


if __name__ == "__main__":
    main()
