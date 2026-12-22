"""Counts over many windings for the spiral fit: python -m recto.axisfree.rays STORE BLOCK [BLOCK ...] --umbilicus FILE

BLOCK is an output folder of `python -m recto.axisfree --long`. STORE is a folder that `fit_spiral.py` reads as winding
inference, in place of the rays of a winding network.

A chain ends at the first step that is not trusted. A sheet does not. So a path goes on from another place of the same
sheet: where a patch has no trusted step, the path slides along its sheet, never on to the next winding, to the nearest
patch that has one. The two ends of a path say how many windings lie between them. The fitter turns this into the same loss as two
crossings of a ray. It draws crossings at least three places apart, so every pair is written as four crossings, three at
the start and one at the end."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .merge import umbilicus

TRUSTED, SLIDE, SPACING = 0.98, 200.0, 48.0  # trust of a step, and voxels: longest slide, and between starts
SHORTEST, LONGEST, EACH = 3, 15, 2  # windings of a pair, as the fitter draws them, and pairs from one path


def paths(point, normal, label, turn, outward, trust):
    """Row k holds, for every start, the patch k windings outward, or -1 where the path has ended.

    The second result says how far the path has turned round the scroll by then, in turns. The normals tell. A path
    that meets a sheet again has to find it gone round as often as the path has counted. If not, it is left out."""
    ok = (outward >= 0) & (trust >= TRUSTED)
    onward, angle = np.where(ok, outward, -1), np.arctan2(normal[:, 1], normal[:, 2]) / (2 * np.pi)
    need, have = np.flatnonzero(~ok), np.flatnonzero(ok)
    if len(have):
        # two more coordinates move other sheets, and other windings of the same sheet, out of reach
        far = np.stack([label * 100 * SLIDE, turn * 5 * SLIDE], 1)
        there, here = (np.hstack([point[k], far[k]]).astype(float) for k in (have, need))
        distance, at = cKDTree(there).query(here, distance_upper_bound=SLIDE, workers=-1)
        found = np.isfinite(distance)
        onward[need[found]] = outward[have[at[found]]]
    cell = np.column_stack([label, np.round(turn), point // SPACING]).astype(np.int64)
    rows = [np.unique(cell, axis=0, return_index=True)[1]]
    turned = [np.zeros(len(rows[0]))]
    for _ in range(LONGEST):
        rows.append(np.where(rows[-1] >= 0, onward[rows[-1]], -1))
        more = angle[rows[-1]] - angle[rows[-2]]
        turned.append(turned[-1] + more - np.round(more))
    rows, sound = np.array(rows), np.ones(len(rows[0]), bool)
    for i, j in itertools.combinations(range(len(rows)), 2):
        again = (rows[j] >= 0) & (label[rows[i]] == label[rows[j]])
        sound &= ~(again & (np.abs(np.abs(turn[rows[j]] - turn[rows[i]]) - (j - i)) >= 0.5))
    return rows[:, sound], np.array(turned)[:, sound]


def pairs(rows, turned, seed=0):
    """Start, end and windings between them. Distance and place on the path are drawn evenly, as the fitter does.

    Slides can carry a path round the scroll, and after a whole turn the count is off by one. So a pair that has turned
    by more than a quarter is left out."""
    draw, steps = np.random.default_rng(seed), (rows >= 0).sum(0) - 1
    long = steps >= SHORTEST
    rows, turned, steps = rows[:, long], turned[:, long], steps[long]
    out, own = [], np.arange(len(steps))
    for _ in range(EACH):
        apart = SHORTEST + np.floor(draw.random(len(steps)) * (steps - SHORTEST + 1)).astype(int)
        first = np.floor(draw.random(len(steps)) * (steps - apart + 1)).astype(int)
        near = np.abs(turned[first + apart, own] - turned[first, own]) <= 0.25
        out.append(np.stack([rows[first, own], rows[first + apart, own], apart], 1)[near])
    return np.unique(np.concatenate(out), axis=0)


def usable(start, end, centre, core=0.0):
    """Which pairs the fitter can use, given the umbilicus.

    It takes two points to be less than half a turn apart, and it turns a pair round whose distance from the umbilicus
    falls by more than half its length. `core` leaves out pairs with an end this near to the umbilicus."""
    arms = [
        np.stack([p[:, k] - np.interp(p[:, 0], centre[:, 0], centre[:, k]) for k in (1, 2)], 1) for p in (start, end)
    ]
    near, far = (np.linalg.norm(a, axis=1) for a in arms)
    beside = (arms[0] * arms[1]).sum(1) > 0
    return beside & (far - near >= -0.5 * np.linalg.norm(end - start, axis=1)) & (np.minimum(near, far) >= core)


def _shard(folder, start, step, place, level, offset):
    arrays = {
        "crossing_level": level.astype(np.int16),
        "crossing_offsets": offset.astype(np.int64),
        "crossing_t": place.astype(np.float32),
        "ray_origin_zyx": start.astype(np.float32),
        "ray_step_zyx": step.astype(np.float32),
        "seed_winding": np.zeros(len(start), np.int16),
    }
    folder.mkdir(parents=True)
    told = {}
    for name, value in arrays.items():
        file = folder / f"{name}.npy"
        np.save(file, value)
        told[name] = {
            "file": file.name,
            "dtype": value.dtype.str,
            "shape": list(value.shape),
            "bytes": file.stat().st_size,
            "sha256": hashlib.sha256(file.read_bytes()).hexdigest(),
        }
    return {"name": folder.name, "num_retained_rays": len(start), "num_crossings": len(place), "arrays": told}


def write_arrays(store, shards, volume=""):
    """A store from rays: for every shard their start and step (z, y, x), and place on the ray and level of every
    crossing, with the first crossing of each ray in `offset`."""
    shards = [_shard(store / f"shard_{i:05d}", *arrays) for i, arrays in enumerate(shards)]
    manifest = {
        "artifact_type": "winding_inference_crossings",
        "format_version": 1,
        "coordinate_order": "zyx",
        "coordinate_space": "reference zarr scale-0 voxels",
        "producer": "scroll-layers recto.axisfree.rays",
        "volume": volume,
        "volume_scale": 1.0,
        "num_rays": sum(s["num_retained_rays"] for s in shards),
        "num_crossings": sum(s["num_crossings"] for s in shards),
        "shards": shards,
    }
    text = json.dumps(manifest, sort_keys=True, separators=(",", ":"))
    manifest["fingerprint"] = hashlib.sha256(text.encode()).hexdigest()
    (store / "manifest.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")


def write(store, blocks, volume=""):
    """A store from pairs: for every block their start, end (z, y, x) and windings."""
    shards = []
    for start, end, windings in blocks:
        length = np.linalg.norm(end - start, axis=1)
        place, level = np.zeros((2, len(start), 4))
        place[:, 3], level[:, 3] = length, windings
        offset = np.arange(len(start) + 1) * 4
        shards.append((start, (end - start) / length[:, None], place.ravel(), level.ravel(), offset))
    write_arrays(store, shards, volume)


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree.rays", description=__doc__.split("\n\n")[0])
    a.add_argument("store", type=Path, help="new folder")
    a.add_argument("blocks", type=Path, nargs="+", help="output folders with long_counts.npz")
    a.add_argument("--umbilicus", type=Path, required=True, help="umbilicus.json of the spiral fit")
    a.add_argument(
        "--scale", type=float, default=1.0, help="voxel side of the volume you fit on, in voxels of level zero"
    )
    a.add_argument("--umbilicus-scale", type=float, help="the same for the umbilicus, if it differs")
    a.add_argument("--core", type=float, default=0.0, help="voxels round the umbilicus to leave out")
    a.add_argument("--volume", default="", help="address of the volume you fit on, noted in the manifest")
    a = a.parse_args()
    if a.store.exists():
        raise SystemExit(f"{a.store} exists")
    centre = umbilicus(a.umbilicus, (a.umbilicus_scale or a.scale) / a.scale)
    blocks = []
    for block in a.blocks:
        with np.load(block / "long_counts.npz") as f:
            start, end, windings = f["start"] / a.scale, f["end"] / a.scale, f["windings"]
        keep = usable(start, end, centre, a.core)
        blocks.append((start[keep], end[keep], windings[keep]))
        print(f"{block.name}: {keep.sum()} of {len(keep)} counts, {windings[keep].mean():.1f} windings on average")
    write(a.store, blocks, a.volume)


if __name__ == "__main__":
    main()
