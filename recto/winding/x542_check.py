"""Evaluate the default PHerc. 139 continuation. Never use meshes to build the graph."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.sparse.csgraph import dijkstra

from .wall import Settings, Unresolved, build
from .x542 import SEED
from .x542_reference import compare, references
from .x542_scan import (
    APRIL,
    JANUARY,
    OFFSET,
    Cached,
    Frame,
    Grid,
    analysis_axes,
    paired,
)


def locations(patch, labels):
    pos = patch.position(analysis_axes())
    lab = {k: v[tuple(patch.cells.T)] for k, v in labels.items()}
    far = (pos[:, 1] <= -2150.0) & np.isfinite(lab["35"])
    clear = (
        far
        & ~np.isfinite(lab["34e"])
        & (lab["35"] - lab["34"] > 60.0)
        & (lab["36"] - lab["35"] > 60.0)
    )
    return pos, lab, far, clear


def route(patch, pos, clear):
    """Select a diagnostic path after reconstruction. Favor well-surrounded edges."""
    if not clear.any():
        raise Unresolved("No path to a separated reference")
    g = patch.graph.tocoo()
    a, b = g.row, g.col
    width = patch.support.astype(float)
    dist = np.hypot(5.0, pos[a, 2] - pos[b, 2])
    penalty = 1.0 + 1.5 / (1.0 + np.minimum(width[a], width[b]))
    edges = sparse.csr_matrix((dist * penalty, (a, b)), shape=g.shape)
    cost, pred = dijkstra(edges, directed=False, indices=patch.origin, return_predecessors=True)
    path = [int(np.where(clear, cost, np.inf).argmin())]
    while path[-1] != patch.origin:
        nxt = pred[path[-1]]
        if nxt < 0:
            raise ValueError("unreachable")
        path.append(int(nxt))
    return np.array(path)


def dense_path(line):
    """Subdivide in fixed Cartesian ZTR. Heights and arc coordinates advance 1.25 um."""
    u = np.arange((len(line) - 1) * 4 + 1) / 4.0
    a = np.stack([np.interp(u, np.arange(len(line)), p) for p in line.T], axis=1)
    a[:, 2] = np.round(a[:, 2] / 1.25) * 1.25
    return a


def native(grid, transform, samples):
    """Interpolate original level-zero samples directly for each section."""
    out = np.empty(samples.shape[:-1], np.uint8)
    for start in range(0, len(samples), 80):
        q = samples[start : start + 80]
        xyz = transform(*np.moveaxis(q, -1, 0))
        lo = np.floor(xyz.min((0, 1))).astype(int)[::-1]
        hi = np.floor(xyz.max((0, 1))).astype(int)[::-1] + 2
        cube = grid.cube(lo, hi)
        out[start : start + len(q)] = ndi.map_coordinates(
            cube, (xyz[:, :, ::-1] - lo).transpose(2, 0, 1), order=1, output=np.uint8
        )
    return out


def native_pair(line, cache, online, frame):
    dense = dense_path(line)
    x = np.arange(-80.0, 131.0, 1.25)
    samples = np.repeat(dense[:, None, :], len(x), axis=1)
    samples[:, :, 2] += x
    api = Grid if online else Cached
    g1 = api(APRIL + "0", cache, workers=4)
    g2 = api(JANUARY + "0", cache, workers=4)
    a = native(g1, frame.april, samples)
    b = native(g2, frame.january, samples + OFFSET)
    return dense, x, a, b, [len(g1.touched), len(g2.touched)]


def spanning(dense, offsets, a, b, dark, start, end):
    """Find a common 4-connected path on the section, with a fixed absolute radial axis."""
    keep = (offsets >= start) & (offsets <= end)
    values = np.maximum(a[:, keep], b[:, keep]) if dark else np.minimum(a[:, keep], b[:, keep])
    rr = dense[:, 2, None] + offsets[None, keep]
    idx = np.rint((rr - rr.min()) / 1.25).astype(int)
    target = np.zeros((len(a), 1 + idx.max()), bool)

    def linked(q):
        target[np.arange(len(a))[:, None], idx] = values <= q if dark else values >= q
        lab, _ = ndi.label(target)
        return bool(np.intersect1d(lab[0, target[0]], lab[-1, target[-1]]).size)

    lo = -1
    hi = 256
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if linked(mid) == dark:
            hi = mid
        else:
            lo = mid
    return int(hi if dark else lo)


def continuity(dense, x, a, b):
    return {
        f"{start:g} to {end:g}": spanning(dense, x, a, b, end <= 0, start, end)
        for start, end in [(-20, -2.5), (-30, -2.5), (-40, 0), (0, 30), (0, 45), (0, 60)]
    }


def settings_list():
    for s, r, a, b, pinch, limit, maxgap, agree in [
        [5, 3.5, 60, 60, 10, 17.5, 200, 20],
        [5, 3.5, 50, 50, 10, 17.5, 200, 20],
        [5, 3.5, 55, 55, 10, 17.5, 200, 20],
        [5, 3.5, 65, 65, 10, 17.5, 200, 20],
        [5, 3.5, 70, 70, 10, 17.5, 200, 20],
        [5, 3.5, 75, 75, 10, 17.5, 200, 20],
        [5, 3.5, 80, 80, 10, 17.5, 200, 20],
        [5, 3.5, 60, 60, 5, 17.5, 200, 20],
        [5, 3.5, 60, 60, 15, 17.5, 200, 20],
        [5, 3.5, 60, 60, 20, 17.5, 200, 20],
        [5, 3.5, 60, 60, 10, 10, 200, 20],
        [5, 3.5, 60, 60, 10, 12.5, 200, 20],
        [5, 3.5, 60, 60, 10, 15, 200, 20],
        [5, 3.5, 60, 60, 10, 20, 200, 20],
        [5, 3.5, 60, 60, 10, 17.5, 150, 20],
        [5, 3.5, 60, 60, 10, 17.5, 250, 20],
        [5, 3.5, 60, 60, 10, 17.5, 200, 10],
        [5, 3.5, 60, 60, 10, 17.5, 200, 15],
        [5, 3.5, 60, 60, 10, 17.5, 200, 25],
        [4, 3, 60, 60, 10, 17.5, 200, 20],
        [6, 4.5, 60, 60, 10, 17.5, 200, 20],
        [8, 5, 60, 60, 10, 17.5, 200, 20],
    ]:
        yield Settings(
            blur=(s, s, r),
            thresholds=(a, b),
            bridge_um=pinch,
            max_step_um=limit,
            max_gap_um=maxgap,
            disagreement_um=agree,
        )


def sensitivity(first, second, labels):
    for settings in settings_list():
        graph = build(analysis_axes(), first, second, settings)
        result = {"settings": vars(settings)}
        for margin in (2, 3, 4):
            try:
                patch = graph.grow(SEED, margin)
                pos, lab, far, clear = locations(patch, labels)
                d = np.stack(
                    [
                        np.abs(lab[k] - pos[:, 2])
                        for k in ("33", "33e", "34", "34e", "35", "36", "37")
                    ]
                )
                nearest = np.argmin(np.nan_to_num(d, nan=np.inf), axis=0) == 4
                result[str(margin)] = {
                    "vertices": len(pos),
                    "seed_distance": patch.seed_distance,
                    "min_t": float(pos[:, 1].min()),
                    "far": [int(far.sum()), int((far & nearest).sum())],
                    "separated": [int(clear.sum()), int((clear & nearest).sum())],
                }
            except Unresolved as exc:
                result[str(margin)] = {"declined": str(exc)}
        yield result


def side_controls(graph, axes, labels, triangles):
    """Both walls of the same gap and neighboring gaps with identical settings."""
    results = {}
    for key, seed in [
        ("lower_inner_gap", (-150.0, 0.0, 9755.0)),
        ("lower_split", SEED),
        ("outer_gap", (-150.0, 0.0, 9955.0)),
        ("upper_pocket", (175.0, -175.0, 9920.0)),
    ]:
        wall = graph.grow(seed)
        points, _, far, clear = locations(wall, labels)
        results[key] = {
            "vertices": len(points),
            "seed_distance_um": wall.seed_distance,
            "minimum_t_um": float(points[:, 1].min()),
            "far_count": int(far.sum()),
            "low": compare(wall.position(axes, "low")[clear], triangles),
            "high": compare(points[clear], triangles),
        }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New results directory")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--fetch", type=Path, metavar="CACHE")
    group.add_argument("--offline", type=Path, metavar="CACHE")
    parser.add_argument(
        "--sensitivity", action="store_true", help="Repeat 22 settings with three erosion counts"
    )
    parser.add_argument(
        "--native", action="store_true", help="Re-sample both native acquisitions along a route"
    )
    args = parser.parse_args()
    cache = args.fetch or args.offline
    online = args.fetch is not None
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)
    frame = Frame(cache, online)
    a, b, info = paired(cache, online, frame)
    graph = build(analysis_axes(), a, b)
    patch = graph.grow(SEED)
    labels, triangles = references(frame, cache, online)
    points, lab, far, clear = locations(patch, labels)
    path = route(patch, points, clear)
    line = points[path]
    record = {
        "ct": info,
        "separated": compare(points[clear], triangles),
        "all_far": compare(points[far], triangles),
        "controls": side_controls(graph, analysis_axes(), labels, triangles),
        "route": {
            "steps": len(path) - 1,
            "length_um": float(np.linalg.norm(np.diff(line, axis=0), axis=-1).sum()),
            "back_steps": int((np.diff(line[:, 1]) < 0).sum()),
            "min_support": int(patch.support[path].min()),
        },
    }
    args.out.mkdir(parents=True, exist_ok=False)
    if args.native:
        samples, x, first, second, counts = native_pair(line, cache, online, frame)
        record["native"] = {
            "stations": len(samples),
            "blocks": counts,
            "joint": continuity(samples, x, first, second),
            "april": continuity(samples, x, first, first),
            "january": continuity(samples, x, second, second),
        }
        np.savez(
            args.out / "sections.npz", ztr=samples, radial_offsets=x, april=first, january=second
        )
    (args.out / "measurements.json").write_text(
        json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(record, indent=2))
    if args.sensitivity:
        with (args.out / "sensitivity.jsonl").open("x", encoding="utf-8") as file:
            for entry in sensitivity(a, b, labels):
                print(json.dumps(entry, allow_nan=False), file=file, flush=True)


if __name__ == "__main__":
    main()
