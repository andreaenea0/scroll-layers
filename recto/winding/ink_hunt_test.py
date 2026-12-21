"""Equal-budget retrieval of one published sheet from unmarked raw CT contexts."""

import argparse
import json
from pathlib import Path
import numpy as np

from .ink_cube import InkCube
from .ink_hunt import weights, observations, modes, mark, sample
from .ink_tiles import readcube
from .ink_trace import anchored, coarse
from .ink_trace_test import distances, panel


def peaks(scores, d):
    selected = []
    for i in np.argsort(-scores, kind="stable"):
        if all(abs(float(d[i] - prev)) >= 12 for prev in selected):
            selected.append(d[i])
            if len(selected) == 3:
                break
    return selected


def methods(chart, scores, seq):
    """Only CT and reader evidence are in scope. All outputs have three slots."""
    wide = coarse(chart)
    p, s, d = observations(chart, wide, scores, seq)
    center = np.full(3, 127.5)
    uniform = [center, center - 48 * wide.ax[2], center + 48 * wide.ax[2]]
    yield "center", [anchored(wide, a) for a in uniform]
    for name, levels in [
        ("peak", peaks(s, d)),
        ("weighted", peaks(weights(p, s), d)),
        ("vote", modes(p, s, d)),
    ]:
        yield name, [anchored(wide, mark(wide, z, p, s, d)) for z in levels]


def measure(chart, grids, q, y):
    # A missing proposal covers no reference point.
    delta = np.full((3, len(q)), np.inf)
    faces = []
    for j, m in enumerate(grids):
        delta[j] = np.nan_to_num(distances(chart, m, q), nan=np.inf)
        ok = np.isfinite(m).all(-1)
        faces.append(int((ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]).sum()))
    result = dict(n=len(y), ink=int(y.sum()), quads=faces)
    for count in (1, 3):
        best = delta[:count].min(0)
        for label, select in [("ink", y), ("blank", ~y)]:
            result[f"{label}{count}"] = [
                int(np.count_nonzero(best[select] <= r)) for r in (2, 4, 8)
            ]
    result["best_ink4"] = int(np.count_nonzero(delta[:, y] <= 4, axis=1).max())
    return result


def check(cache, case, net, fetch=False):
    for k, v, start, _, _, q, y, _ in panel(cache, case, fetch):
        field = InkCube(readcube(v, start), None, net)
        scores, seq = sample(field)
        for name, grids in methods(field.leaves, scores, seq):
            yield dict(case=case, tile=k, method=name, **measure(field.leaves, grids, q, y))


def main():
    from .ink_argus import reader

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument(
        "--case", type=int, nargs="+", choices=[0, 1, 2, 58, 60], default=[0, 1, 2, 58, 60]
    )
    parser.add_argument("--threads", type=int, default=2)
    a = parser.parse_args()
    net = reader(a.weights, fetch=a.fetch, threads=a.threads)
    for case in a.case:
        for record in check(a.cache, case, net, a.fetch):
            print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
