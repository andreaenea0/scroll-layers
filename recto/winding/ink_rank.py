"""Equalize score scales across internal leaves of a single Ink Cube.

Each level uses its own valid reader response distribution. No labels,
outside voxels, other cubes, mesh positions or query coordinates enter it.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.special import expit, logit

from .disk_ct import volume
from .ink_1447 import pin
from .ink_cube import InkCube
from .ink_pairs import columns, inventory, queries, report
from .ink_tiles import blocks, readcube, tent, tilt


def equalize(image):
    active = image > 0
    z = logit(np.clip(image, 1.0e-5, 1.0 - 1.0e-5))
    levels = np.sort(z[active])
    answer = np.zeros_like(image)
    if levels.size:
        r = np.searchsorted(levels, z[active], side="left").astype("f4") / len(levels)
        answer[active] = expit((2.4 / 0.42) * (r - 0.80))
    return answer


class RankedCube(InkCube):
    """Use mode 'source' to access the unchanged ablation in the same instance."""

    def __init__(self, cube, radial, reader):
        super().__init__(cube, radial, reader)
        self.calibrated = {}
        self.mode = "rank"

    def sheet(self, k):
        native = super().sheet(k)
        if self.mode == "source" or native is None:
            return native
        if self.mode not in ("rank", "mix"):
            raise ValueError("Check ranking mode")
        if k not in self.calibrated:
            self.calibrated[k] = equalize(native[1])
        ranked = self.calibrated[k]
        if self.mode == "mix":
            ranked = 0.7 * ranked + 0.3 * native[1]
        return native[0], ranked


def confirmation(root):
    """Return all omitted columns, and membership in the distinct-origin subset."""
    primary = columns(root)
    originals = {tuple(a) for a, _ in blocks(queries(primary))}
    other = columns(root, complement=True)
    mask = np.ones(len(other["y"]), bool)
    for start, idx in blocks(queries(other)):
        if tuple(start) in originals:
            mask[idx // 14] = False
    return other, mask


def summaries(pair, mask, scores):
    groups = {"all": np.ones(len(mask), bool), "new_origins": mask}
    result = {}
    for group, idx in groups.items():
        subset = {key: value[idx] for key, value in pair.items()}
        result[group] = dict(inventory=inventory(subset))
        for j, mode in enumerate(("source", "rank", "mix")):
            result[group][mode] = report(subset, scores[..., j][idx])
    return result


def measure(v, line, read, q, progress=None, *, dense=False):
    items = blocks(q)
    num = np.zeros((len(q), 3))
    den = np.zeros(len(q))
    calls = 0
    t0 = time.perf_counter()
    for i, (start, idx) in enumerate(items):
        box = RankedCube(readcube(v, start), tilt(start, line), read)
        local = q[idx] - start
        weight = tent(local)
        for j, method in enumerate(("source", "rank", "mix")):
            box.mode = method
            if dense:
                score = ndi.map_coordinates(box.dense(), local.T, order=1, mode="nearest")
            else:
                score = box.at(local)
            num[idx, j] += weight * score
        den[idx] += weight
        calls += box.calls
        if progress:
            progress(i + 1, len(items))
        del box
    if not (den > 0).all():
        raise ValueError("Uncovered queries")
    return (num / den[:, None]).astype("f4"), dict(
        crops=len(items), reader_calls=calls, seconds=time.perf_counter() - t0
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weights", type=Path, help="If omitted, list label counts only")
    parser.add_argument("--development", action="store_true", help="Run on the original 62 crops")
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--fetch", type=Path)
    inputs.add_argument("--offline", type=Path)
    args = parser.parse_args()
    cache = args.fetch or args.offline
    root = cache / "benchmark1447"
    online = bool(args.fetch)
    pin(root, online)
    if args.development:
        subset = columns(root)
        new = np.ones(len(subset["y"]), bool)
    else:
        subset, new = confirmation(root)
    result = dict(all=inventory(subset))
    if not args.development:
        result["new_origins"] = inventory({k: v[new] for k, v in subset.items()})
    if args.weights:
        from .ink_argus import reader

        v = volume("PHerc1447", "20250521151220", cache, online)
        line = np.array(json.loads((root / "umbilicus.json").read_bytes())["points_zyx"])

        def progress(i, total):
            if i % 10 == 0 or i == total:
                print(f"{i}/{total}", file=sys.stderr, flush=True)

        s, detail = measure(v, line, reader(args.weights, fetch=online), queries(subset), progress)
        result = summaries(subset, new, s.reshape(-1, 2, 7, 3))
        if args.development:
            del result["new_origins"]
        result["inference"] = detail
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
