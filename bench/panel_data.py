"""Prepare numerical comparison panels. No inference and no CT rendering here.

Recreate an ATLAS display grid at 10 by 20 voxels, then score the saved
predictions against the full, verified ATLAS mesh. Each output file carries
the same input ID and four display meshes rounded to 0.001 voxel. All metrics
are computed before rounding. Omit --baseline for a two-way comparison.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import sources, run
from .metric import Reference, orient, _valid_faces


def reference_display(raw, site):
    """Sample the original surface at nominal output vertex locations.

    Like the forward metric, each lane is fixed to a fractional column in
    the seed row. Arc lengths increase down that lane. The original source
    can stop short of 240 voxels. Never extrapolate it for display.
    """
    g = orient(raw, site["heading"]).astype(np.float64)
    r, a, b = [site[k] for k in ("row", "lo", "hi")]
    cells = _valid_faces(g, 2.)
    line = g[r, a:b]
    knots = np.r_[0., np.linalg.norm(np.diff(line, axis=0), axis=1).cumsum()]
    if knots[-1] < 360.:
        raise ValueError("Reference seed is too short")
    grid = np.full((13, 37, 3), -1.)
    for j, at in enumerate(np.interp(np.arange(37)*10., knots, np.arange(a, b))):
        col = min(int(at), b-2)
        frac = at-col
        lane = (1.-frac)*g[r:, col]+frac*g[r:, col+1]
        ok = cells[r:, col]
        length = int(np.cumprod(ok).sum())+1
        if length < 2:
            continue
        lane = lane[:length]
        y = np.r_[0., np.linalg.norm(np.diff(lane, axis=0), axis=1).cumsum()]
        depths = np.arange(13)*20.
        inside = depths <= y[-1]
        for k in range(3):
            grid[inside, j, k] = np.interp(depths[inside], y, lane[:, k])
    return grid


def display(xyz, valid):
    if (xyz.shape != (*valid.shape, 3) or valid.shape[1] != 37 or len(xyz) > 13
            or not np.isfinite(xyz[valid]).all() or (xyz[valid] < 0.).any()):
        raise ValueError("Incompatible display grid")
    padded = np.full((13, 37, 3), -1.)
    padded[:len(xyz)] = np.where(valid[:, :, None], xyz, -1.)
    return padded.round(3).tolist()


def prepare(cache, folder, key, baseline=None):
    doc, _ = sources.protocol(cache)
    site = doc["starts"][key]
    prompt = sources.prompts({key: site})[key]
    version = run.digest(run.sources_sha())
    path = folder / "predictions" / (key+".npz")
    result, info = run.read_prediction(path, run._identity(prompt, version))
    grid = sources.reference(cache, key, site)
    target = reference_display(grid, site)
    ref = Reference(grid, site)
    surfaces = {"ATLAS reference": display(target, (target >= 0.).all(2))}
    scores = {}
    if baseline:
        record = baseline / "records" / key
        data = json.loads((record / "info.json").read_bytes())
        src = record / "grid.npz"
        if (hashlib.sha256(src.read_bytes()).hexdigest() != data["grid_sha256"]
                or data["prompt_sha256"] != run.digest(prompt)
                or data["ct"]["mode"] != "native"):
            raise ValueError("Wrong baseline grid or prompt")
        with np.load(src, allow_pickle=False) as example:
            for name, title in (("villa", "Villa 0.50"), ("accepted", "CT accept")):
                xyz, valid = example[name+"_xyz"], example[name+"_ok"]
                scores[title] = ref.score(xyz, valid)
                surfaces[title] = display(xyz, valid)
    scores["Scroll Layers"] = ref.score(result.xyz, result.valid)
    surfaces["Scroll Layers"] = display(result.xyz, result.valid)
    return dict(id=key, ct=info["ct"], grids=surfaces, metrics=scores,
                acquisition=prompt["volume_url"], revision=version)


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--run", type=Path, required=True)
    cli.add_argument("--baseline", type=Path, help="directory with native.py records")
    cli.add_argument("--ids", nargs="+", required=True, help="evaluation start IDs")
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args(argv)
    for key in args.ids:
        panel = prepare(args.cache, args.run, key, args.baseline)
        run._write_json(args.out/(key+".json"), panel)
        print(key, run.digest(panel), panel["metrics"]["Scroll Layers"]["coverage"])


if __name__ == "__main__":
    main()
