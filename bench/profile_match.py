"""Evaluate the fixed normal-profile alignment method at pitch 2 or 20."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from bench.dense import metrics
from bench.paired_inputs import VOLUMES, choose, hide, hole, inputs
from bench.profile_set import coarse_tiles, fine_tiles
from recto.flow.volume import Volumes
from recto.winding.data import sample
from scroll_layers.dense import interpolate, normals, repair
from scroll_layers.profile_match import propose

COLUMNS = ("rmse", "normal_mae", "over6", "over8", "over20", "maximum", "flips", "render_mae")
COUNT = {"irregular": 233, "fine": 356, "paired": 141}


def m7(cache, scan, fetch):
    """Use a native M7 volume, at the exact scan date in the manifest."""
    label, date = scan.split("-")
    vol = Volumes(cache, online=fetch)
    vol.keys = {
        "m7": f"{label}/representations/predictions/surfaces/{date}-surface-20260413222639-surface-m7-L0-th0.2.zarr"
    }
    vol.shape = tuple(json.loads(vol.read("m7", ".zarray"))["shape"])
    vol.validate("m7")
    return vol


def paired(cache, fetch):
    meshes, pairs = inputs(Path(cache), fetch)
    sites = choose(meshes, pairs)
    blank = hide(meshes, sites)
    for name, site in sorted(sites.items()):
        s = site["scan"]
        sl, mask = hole(site)
        ref = meshes[site["source"]][sl]
        q = blank[site["source"]][sl]
        if (q[mask] != -1).any() or not np.array_equal(q[~mask], ref[~mask]):
            raise ValueError("Check published masks")
        yield s + "-" + VOLUMES[s], name, ref, mask


def stats(p, ref, m, ct=None, origin=None):
    if not np.array_equal(p[~m], ref[~m]) or not np.isfinite(p).all():
        raise ValueError("Invalid prediction")
    delta = (p.astype(float) - ref)[m]
    error = np.linalg.norm(delta, axis=1)
    n = normals(ref)[m]
    normal_error = abs((n * delta).sum(-1))
    render = None if ct is None else float(metrics(p, ref, m, ct, origin)[3])
    if render is not None and not np.isfinite(render):
        raise ValueError("Invalid CT result")
    return [
        float(np.sqrt(np.mean(error**2))),
        float(normal_error.mean()),
        int((error > 6).sum()),
        int((error > 8).sum()),
        int((error > 20).sum()),
        float(error.max()),
        int(((normals(p)[m] * n).sum(-1) <= 0).sum()),
        render,
    ]


def scores(cohort, cache, fetch):
    volumes = {}
    tiles = {"paired": paired, "irregular": coarse_tiles, "fine": fine_tiles}[cohort](cache, fetch)
    for scan, key, ref, m, *block in tiles:
        q = ref.copy()
        q[m] = -1.0
        predictions = {"plate": interpolate(q, m)}
        if cohort == "fine":
            ct, start = block

            def read(xyz):
                return map_coordinates(
                    ct, (xyz - start)[..., ::-1].transpose(2, 0, 1), order=1, output=np.float32
                )

            predictions["joint"] = repair(q, m, ct, start)
            predictions["flow"] = propose(q, m, read, source="ct2")
        else:
            if scan not in volumes:
                volumes[scan] = m7(cache, scan, fetch)

            def read(xyz):
                return sample(volumes[scan], "m7", xyz)

            predictions["flow"] = propose(q, m, read)
        for method, p in predictions.items():
            yield [
                scan,
                key,
                int(m.sum()),
                method,
                *stats(p, ref, m, *block),
                hashlib.sha256(p.astype("<f4").tobytes()).hexdigest(),
            ]


def export(rows, cohort, path):
    groups = {}
    expected = {"plate", "flow", "joint"} if cohort == "fine" else {"plate", "flow"}
    for scan, key, _, name, *values in rows:
        record = groups.setdefault((scan, key), {})
        if name in record:
            raise ValueError("Repeated prediction")
        record[name] = values[0]
    if len(groups) != COUNT[cohort] or any(set(g) != expected for g in groups.values()):
        raise ValueError("Incomplete scores")
    with path.open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["scan", "case", "points", "method", *COLUMNS, "xyz_sha256"])
        writer.writerows(sorted(rows))
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("cohort", choices=COUNT)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    rows = list(scores(args.cohort, args.cache, args.fetch))
    groups = export(rows, args.cohort, args.output)
    profiles = {}
    for s in sorted({s for s, _ in groups}):
        rows = [v for (k, _), v in groups.items() if k == s]
        profiles[s] = {method: float(np.mean([v[method] for v in rows])) for method in rows[0]}
    print(json.dumps(profiles, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
